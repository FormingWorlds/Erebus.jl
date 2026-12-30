# Symbols and Abbreviations

This reference page maps the physical symbols and standard abbreviations used in [Model Overview](../explanations/model_overview.md) and its two architecture diagrams to their units, configuration fields, and source functions in `Erebus.jl`.
Equation-specific symbols in [Governing Equations](../explanations/governing_equations.md) are defined inline where each governing equation is introduced, using the same primary notation.
Look up a symbol in the table of its evolutionary epoch, execution stage, or geometry subsection (see [Numerical Execution Pipeline](../explanations/model_overview.md#Numerical-Execution-Pipeline) and [Geometry Convention](../explanations/model_overview.md#Geometry-Convention)).
Note that $\phi$ denotes rock pore fraction, whereas subscripted forms denote distinct thresholds or phase fractions: molten-metal volume fraction $\phi_\mathrm{m}$, silicate rheological melt threshold $\phi_\mathrm{crit}$, residual trapped metal fraction $\phi_\mathrm{res}$, and water-porosity floor $\phi_\mathrm{min}$.

---

## Planetesimal Evolution Timeline Symbols

The table below lists the physical quantities shown in the four-epoch planetesimal diagram on the landing page and in [Model Overview](../explanations/model_overview.md#The-Physical-Scenario).

| Epoch | Symbol | Meaning | Unit | Source Function or Config Key |
|:---|:---|:---|:---|:---|
| **I** | $\dot{M}_\mathrm{acc}$ | Pebble and embryo mass accretion rate | $\text{kg/s}$ | `accrete!` (`src/simulation/steps/accrete.jl`) |
| **I** | $T_\mathrm{amb}(t)$ | Time-dependent protoplanetary disk gas temperature | $\text{K}$ | `prepare_step_ambient!` (`src/simulation/steps/prepare_step.jl`) |
| **I** | $R(t)$ | Current outer planetesimal radius | $\text{m}$ | `state.accumulators.rplanet` (`src/simulation/steps/accrete.jl`) |
| **I** | $\phi(r)$ | Radial rock pore volume fraction | dimensionless | `PorosityConfig` (`src/config.jl`), `src/particles.jl` |
| **I** | $L_\mathrm{box}$ | Square 2-D computational box side length ($x_\mathrm{size}$) | $\text{m}$ | `telescope_domain!` (`src/simulation/steps/telescope_domain.jl`) |
| **II** | $Q_\mathrm{ice}$ | Conservative pore-ice fusion enthalpy rate over $[T_\mathrm{m,fluid}, T_\mathrm{m,fluid} + \Delta T_\mathrm{ice}]$ | $\text{W/m}^3$ | `solve_thermal_energy!` (`src/simulation/steps/solve_thermal_energy.jl`) |
| **II** | $L_\mathrm{f}$ | Specific latent heat of water-ice fusion ($333.55\;\text{kJ/kg}$) | $\text{J/kg}$ | `thermodynamics.Lᶠ` (`src/config.jl`) |
| **II** | $T_\mathrm{m,fluid}, \Delta T_\mathrm{ice}$ | Pore-ice melting onset (`tmfluidphase`) and fusion ramp width (`dT_ice`) | $\text{K}$ | `thermodynamics.tmfluidphase`, `thermodynamics.dT_ice` (`src/config.jl`) |
| **II** | $\mathbf{q}_\mathrm{D}$ | Darcy pore-fluid volume flux vector | $\text{m/s}$ | `reconstruct_darcy_fluxes!` (`src/numerics/stokes_darcy.jl`) |
| **II** | $P_\mathrm{eff}, \sigma_\mathrm{t}$ | Terzaghi effective pressure ($P_\mathrm{t} - P_\mathrm{f}$) and rock tensile strength (`tenssolidm`) | $\text{Pa}$ | `materials.tenssolidm` (`src/config.jl`), `src/physics/poroelasticity.jl` |
| **II** | $S_\mathrm{vent}$ | Surface pore-fluid venting rate (evaluated in Stage 5, applied in Stage 8) | $\text{s}^{-1}$ | `vent_state` (`src/numerics/thermal.jl`) |
| **II** | $T_\mathrm{dehyd}(P)$ | Breakdown temperature of serpentine at pressure $P$ (Pa). The mineral law uses the weight per unit area of the material above the marker plus surface pressure. The other laws use pore pressure. | $\text{K}$ | [Mineral data](../explanations/hydration_and_hydrothermal.md#Breakdown-of-lizardite-at-rock-pressure), `serpentine_temperature` and `_dehydration_equilibrium_temperature` (`src/physics/serpentinization.jl`) |
| **III** | $\mathbf{J}_\mathrm{Fe}$ | Molten metal segregation volume flux vector | $\text{m/s}$ | `apply_metal_segregation!` (`src/numerics/segregation.jl`) |
| **III** | $D_i^{\mathrm{met/sil}}$ | Metal-silicate volatile partition coefficient ($i \in \{\mathrm{H, C, N, S}\}$) | dimensionless | `equilibrate_metal_silicate_volatiles!` (`src/physics/metal_partitioning.jl`) |
| **III** | $F_\mathrm{m}$ | Silicate melt fraction | dimensionless | `compute_melt_fraction` (`src/physics/melting_convection.jl`) |
| **III** | $\phi_\mathrm{crit}$ | Rheological disaggregation melt-fraction threshold | dimensionless | `melting.phi_crit` (`src/config.jl`) |
| **III** | $k_\mathrm{eff}$ | Effective thermal conductivity with subgrid convection | $\text{W/(m}\cdot\text{K)}$ | `regularized_soft_turbulence_conductivity` (`src/physics/melting_convection.jl`) |
| **III** | $\Delta\mathrm{IW}$ | Oxygen fugacity $\log_{10}$ offset relative to Iron-Wüstite | $\log_{10}\text{ unit}$ | `src/redox.jl` |
| **III** | $T(\tau_\mathrm{IR})$ | Atmospheric temperature at infrared optical depth $\tau_\mathrm{IR}$ | $\text{K}$ | `compute_guillot_surface_temperature` (`src/atmosphere.jl`) |
| **III** | $F_\mathrm{rad}$ | Radiative surface heat flux to space or disk | $\text{W/m}^2$ | `apply_surface_radiation!` (`src/simulation/steps/prepare_step.jl`) |
| **IV** | $R_\mathrm{core}$ | Segregated metallic core radius diagnostic (`state.accumulators.rcore`) | $\text{m}$ | `compute_core_volatile_budgets` (`src/physics/metal_partitioning.jl`) |

---

## Execution Pipeline Symbols: Stages 1 to 6

The tables below map the variables of Stages 1 through 6 in `src/simulation/loop.jl` to their units and implementation modules.
Stages 4, 5, and 6 repeat up to $n_\mathrm{iter}$ (`solver.max_thermochemical_iterations`, default `50`) inside `solve_thermomechanical_iterations!` (`src/simulation/steps/solve_thermomechanical.jl`).

### Stage 1: Ambient and Accretion

| Symbol | Meaning | Unit | Source Function or Config Key |
|:---|:---|:---|:---|
| $R, R(t)$ | Initial or active outer planetesimal radius | $\text{m}$ | `geometry.rplanet` (`src/config.jl`), `accrete!` (`src/simulation/steps/accrete.jl`) |
| $\dot{M}_\mathrm{acc}$ | Active step mass accretion rate (`dM_trial_step / dt`) | $\text{kg/s}$ | `accrete!` (`src/simulation/steps/accrete.jl`) |
| $T_\mathrm{amb}(t)$ | Disk or ambient boundary temperature | $\text{K}$ | `prepare_step_ambient!` (`src/simulation/steps/prepare_step.jl`) |

### Stage 2: Radiogenic Heating and Pyrolysis

| Symbol | Meaning | Unit | Source Function or Config Key |
|:---|:---|:---|:---|
| $Q_i$ | Step-averaged specific radiogenic power over $[t, t + \Delta t]$ | $\text{W/kg}$ | `Q_radiogenic`, `radiogenic_step_average_factor` (`src/physics/radioactivity.jl`) |
| $f_i$ | Host-element atoms per kilogram of bulk rock | $\text{kg}^{-1}$ | `thermodynamics.f_al`, `thermodynamics.f_fe` (`src/config.jl`) |
| $r_i$ | Initial isotope abundance ratio ($^{26}\mathrm{Al}/^{27}\mathrm{Al}$, $^{60}\mathrm{Fe}/^{56}\mathrm{Fe}$) | dimensionless | `thermodynamics.ratio_al`, `thermodynamics.ratio_fe` (`src/config.jl`) |
| $E_i$ | Energy released per radioactive decay event | $\text{J}$ | `thermodynamics.E_al`, `thermodynamics.E_fe` (`src/config.jl`) |
| $t_{1/2,i}$ | Radionuclide half-life | $\text{s}$ | `thermodynamics.t_half_al`, `thermodynamics.t_half_fe` (`src/config.jl`) |
| $t$ | Elapsed physical time after CAI formation | $\text{s}$ | `radiogenic_heating!` (`src/simulation/steps/radiogenic_heating.jl`) |

### Stage 3: Marker-to-Grid Mapping, Melt, and Gravity

| Symbol | Meaning | Unit | Source Function or Config Key |
|:---|:---|:---|:---|
| $\Phi$ | Gravitational potential | $\text{m}^2/\text{s}^2$ | `solve_gravity!` (`src/simulation/steps/solve_gravity.jl`) |
| $\mathbf{g}, g$ | Gravitational acceleration vector and scalar magnitude | $\text{m/s}^2$ | `solve_gravity!` (`src/simulation/steps/solve_gravity.jl`) |
| $G$ | Newtonian gravitational constant | $\text{m}^3/(\text{kg}\cdot\text{s}^2)$ | `src/constants.jl` |
| $\rho$ | Bulk cell mixture density | $\text{kg/m}^3$ | `interpolate_markers_to_grid!` (`src/simulation/steps/interpolate_markers_to_grid.jl`) |
| $T$ | Local temperature | $\text{K}$ | `interpolate_markers_to_grid!` (`src/simulation/steps/interpolate_markers_to_grid.jl`) |
| $T_\mathrm{s}, T_\mathrm{l}$ | Silicate solidus and liquidus temperatures | $\text{K}$ | `melting.T_solidus`, `melting.T_liquidus` (`src/config.jl`) |
| $\sigma_\mathrm{SB}$ | Stefan-Boltzmann radiation constant | $\text{W/(m}^2\cdot\text{K}^4)$ | `thermodynamics.sigma_sb` (`src/config.jl`) |

### Stage 4: Hydration and Dehydration

| Symbol | Meaning | Unit | Source Function or Config Key |
|:---|:---|:---|:---|
| $\mathrm{W_{sil}}, \mathrm{D_{sil}}, \mathrm{H_2O}$ | Hydrous silicate (serpentine), anhydrous silicate (olivine), and pore water phases | dimensionless | `perform_thermochemical_reaction!` (`src/physics/serpentinization.jl`) |
| $X_\mathrm{W}, X_\mathrm{D}$ | Molar fractions of hydrous and anhydrous silicate | dimensionless | `perform_thermochemical_reaction!` (`src/physics/serpentinization.jl`) |
| $\Delta t_\mathrm{r}, t_c$ | Reaction relaxation time and pore-water ceiling clamp time ($t_c \le \Delta t_\mathrm{r}$) | $\text{s}$ | `compute_Δtreaction`, `perform_thermochemical_reaction!` (`src/physics/serpentinization.jl`) |
| $\Delta t_\mathrm{prev}$ | Active time step of the preceding reaction pass | $\text{s}$ | `solve_thermomechanical_iterations!` (`src/simulation/steps/solve_thermomechanical.jl`) |
| $\Delta G$ | Effective reaction driving free energy ($\Delta G < 0$ drives dehydration) | $\text{J/mol}$ | `compute_gibbs_free_energy` (`src/physics/serpentinization.jl`) |
| $\Delta H, \Delta S$ | Molar reaction enthalpy and entropy changes | $\text{J/mol}$, $\text{J/(mol}\cdot\text{K)}$ | `reaction.delta_H`, `reaction.delta_S` (`src/config.jl`) |
| $\Delta V, R_\mathrm{gas}$ | Solid-fluid molar volume change and universal gas constant | $\text{m}^3/\text{mol}$, $\text{J/(mol}\cdot\text{K)}$ | `src/constants.jl` |

### Stage 5: Hydro-Mechanical Stokes-Darcy

| Symbol | Meaning | Unit | Source Function or Config Key |
|:---|:---|:---|:---|
| $\mathbf{v}_\mathrm{s}$ | Solid matrix velocity vector | $\text{m/s}$ | `assemble_hydromechanical_lse!` (`src/numerics/stokes_darcy.jl`) |
| $P_\mathrm{t}, P_\mathrm{f}$ | Total pressure and pore-fluid pressure | $\text{Pa}$ | `assemble_hydromechanical_lse!` (`src/numerics/stokes_darcy.jl`) |
| $\Delta P_\mathrm{t}, \Delta P_\mathrm{f}$ | Step increments of total and pore-fluid pressure | $\text{Pa}$ | `assemble_hydromechanical_lse!` (`src/numerics/stokes_darcy.jl`) |
| $\phi, \eta_\phi$ | Rock pore volume fraction and bulk compaction viscosity | dimensionless, $\text{Pa}\cdot\text{s}$ | `assemble_hydromechanical_lse!` (`src/numerics/stokes_darcy.jl`) |
| $n_m, N_m$ | Silicate and water amounts of a rock marker (`n_rock_m`) | $\text{mol}$, or $\text{mol/m}$ with planar flow | `fill_rock_amounts!`, `rock_water_mass` (`src/particles.jl`) |
| $V_{p,m}, f_m$ | Pore volume of a marker and the share of it that flow and vents remove in a step | $\text{m}^3$ ($\text{m}^2$ with planar flow), dimensionless | `marker_pore_volume`, `pore_water_loss` (`src/particles.jl`) |
| $f, f_\mathrm{cell}$ | Melted fraction of the pore water of a marker, and of the rock around a pressure node | dimensionless | `pore_liquid_fractions!`, `pore_water_share!` (`src/particles.jl`) |
| $V_\mathrm{drain}$ | Largest pore volume that a vent can take from a marker | $\text{m}^3$ ($\text{m}^2$ with planar flow) | `drainable_pore_volume` (`src/particles.jl`) |
| $\beta_\mathrm{d}$ | Drained porous bulk compressibility | $\text{Pa}^{-1}$ | `assemble_hydromechanical_lse!` (`src/numerics/stokes_darcy.jl`) |
| $K_\mathrm{BW}$ | Biot-Willis poroelastic coupling coefficient ($1 - \beta_\mathrm{s}/\beta_\mathrm{d}$) | dimensionless | `compute_biot_willis_coefficient` (`src/physics/poroelasticity.jl`) |
| $\Gamma_\mathrm{r}$ | Reaction solid and pore-fluid volume source rates (`DMP`, `DQPF`) | $\text{s}^{-1}$ | `assemble_hydromechanical_lse!` (`src/numerics/stokes_darcy.jl`) |
| $k, \Delta x$ | Dynamic rock permeability and uniform grid spacing | $\text{m}^2$, $\text{m}$ | `reconstruct_darcy_fluxes!` (`src/numerics/stokes_darcy.jl`) |
| $\eta_\mathrm{f}, \rho_\mathrm{f}$ | Pore-fluid dynamic viscosity and density | $\text{Pa}\cdot\text{s}$, $\text{kg/m}^3$ | `reconstruct_darcy_fluxes!` (`src/numerics/stokes_darcy.jl`) |

### Stage 6: Thermal Energy and Segregation

| Symbol | Meaning | Unit | Source Function or Config Key |
|:---|:---|:---|:---|
| $\mathrm{D}/\mathrm{D}t$ | Lagrangian material derivative following the solid matrix | $\text{s}^{-1}$ | `solve_thermal_energy!` (`src/simulation/steps/solve_thermal_energy.jl`) |
| $\rho c_{p,\mathrm{app}}$ | Apparent silicate volumetric heat capacity | $\text{J/(m}^3\cdot\text{K)}$ | `rhocp_apparent_silicate` (`src/physics/melting_convection.jl`) |
| $C_\mathrm{ice}$ | Pore-ice fusion ramp heat capacity over $[T_\mathrm{m,fluid}, T_\mathrm{m,fluid} + \Delta T_\mathrm{ice}]$ | $\text{J/(m}^3\cdot\text{K)}$ | `solve_thermal_energy!` (`src/simulation/steps/solve_thermal_energy.jl`) |
| $\Delta T_\mathrm{max}$ | Maximum allowed nodal temperature change per step (`time.DTmax`) | $\text{K}$ | `TimeConfig` (`src/config.jl`) |
| $Q_\mathrm{radiogenic}$ | Step-averaged radiogenic volumetric heating | $\text{W/m}^3$ | `radiogenic_heating!` (`src/simulation/steps/radiogenic_heating.jl`) |
| $Q_\mathrm{shear}, Q_\mathrm{adiabatic}$ | Shear/compaction/Darcy dissipation and adiabatic heating | $\text{W/m}^3$ | `compute_shear_heating!`, `compute_adiabatic_heating!` (`src/physics/dissipation.jl`) |
| $Q_\mathrm{seg}$ | Gravitational plus counterflow sensible segregation heat | $\text{W/m}^3$ | `apply_metal_segregation!` (`src/numerics/segregation.jl`) |
| $X_\mathrm{Fe}, X_\mathrm{fem}$ | Bulk metal volume fraction and molten metal share | dimensionless | `apply_metal_segregation!` (`src/numerics/segregation.jl`) |
| $\phi_\mathrm{m}, \phi_\mathrm{res}$ | Molten metal fraction ($X_\mathrm{Fe} X_\mathrm{fem}$) and residual trap threshold | dimensionless | `metal_segregation_velocity` (`src/physics/core_dynamics.jl`), `coreformation.phi_residual` |
| $v_\mathrm{perc}, \mathbf{v}_\mathrm{seg}$ | Porous metal percolation speed and full metal segregation velocity | $\text{m/s}$ | `_percolation_interstitial_velocity`, `metal_segregation_velocity` (`src/physics/core_dynamics.jl`) |
| $k_\mathrm{Fe}, \eta_\mathrm{Fe}, \Delta\rho$ | Molten-metal permeability, dynamic viscosity, and metal-silicate density contrast | $\text{m}^2$, $\text{Pa}\cdot\text{s}$, $\text{kg/m}^3$ | `metal_permeability`, `metal_segregation_velocity` (`src/physics/core_dynamics.jl`) |

---

## Execution Pipeline Symbols: Stages 7 to 10

The tables below list the marker update, atmospheric coupling, advection, telescoping, and time-stepping symbols of Stages 7 through 10.

### Stages 7 and 9: Marker Stress, Advection, and Domain Doubling

| Symbol | Meaning | Unit | Source Function or Config Key |
|:---|:---|:---|:---|
| $\sigma_m, \sigma_\mathrm{grid}$ | Marker and interpolated grid deviatoric stresses | $\text{Pa}$ | `diffuse_and_update_markers!` (`src/simulation/steps/diffuse_and_update_markers.jl`) |
| $\Delta\sigma_m$ | Subgrid viscoelastic stress relaxation increment on marker $m$ | $\text{Pa}$ | `diffuse_and_update_markers!` (`src/simulation/steps/diffuse_and_update_markers.jl`) |
| $d_s, \tau_\mathrm{M}$ | Subgrid stress diffusion coefficient and Maxwell relaxation time | dimensionless, $\text{s}$ | `solver.dsubgrids` (`src/config.jl`), `diffuse_and_update_markers!` |
| $\mathbf{x}_m, \mathbf{v}(\mathbf{x}_m)$ | Marker 2-D coordinate vector and interpolated RK4 velocity | $\text{m}$, $\text{m/s}$ | `advect_markers!` (`src/simulation/steps/advect_markers.jl`) |
| $R_\mathrm{tel}$ | Domain doubling radius threshold ($0.70 \cdot x_\mathrm{size}/2$ by default, compared against $R(t)$) | $\text{m}$ | `should_telescope_domain` (`src/telescoping.jl`), `telescoping.r_threshold_fraction` |

### Stages 8 and 10: Surface Venting, Atmosphere, and Time Advance

| Symbol | Meaning | Unit | Source Function or Config Key |
|:---|:---|:---|:---|
| $T_\mathrm{int}, T_\mathrm{eq}$ | Interior radiating temperature and irradiation equilibrium temperature | $\text{K}$ | `compute_guillot_surface_temperature` (`src/atmosphere.jl`) |
| $\tau_\mathrm{IR}, f_\gamma(\tau_\mathrm{IR})$ | Thermal infrared optical depth and semi-grey temperature factor | dimensionless | `compute_guillot_surface_temperature` (`src/atmosphere.jl`) |
| $q_{\mathrm{D,face}}$ | Outward Darcy volume flux across a venting surface face | $\text{m/s}$ | `compute_vent_conductance!` (`src/numerics/thermal.jl`) |
| $\phi_\mathrm{min}$ | Minimum residual water-filled rock porosity floor | dimensionless | `poroelasticity.phimin` (`src/config.jl`) |
| $\Delta t$ | Active computational time step | $\text{s}$ | `state.dt` (`src/simulation/loop.jl`) |
| $\mathrm{step}$ | Active simulation step index | dimensionless | `state.timestep` (`src/simulation/loop.jl`) |
| $t_\mathrm{end}, n_\mathrm{steps}$ | Termination time (`time.endtime`) and maximum step count (`time.n_steps`) | $\text{yr}$, dimensionless | `TimeConfig` (`src/config.jl`) |

---

## Spherical Geometry Convention Symbols

The table below lists the 2-D-to-3-D spherical mapping variables defined in [Geometry Convention](../explanations/model_overview.md#Geometry-Convention).

| Symbol | Meaning | Unit | Source Function or Config Key |
|:---|:---|:---|:---|
| $w_\mathrm{3D}$ | Out-of-plane spherical marker integration length ($2r_m$) | $\text{m}$ | `marker_out_of_plane_length` (`src/geometry.jl`) |
| $r_m, r_\mathrm{inner}$ | Marker radial distance from $(x_\mathrm{center}, y_\mathrm{center})$ and inner shell radius | $\text{m}$ | `marker_out_of_plane_length` (`src/geometry.jl`) |
| $A_m$ | Cross-sectional marker area ($\Delta x_m \Delta y_m$) | $\text{m}^2$ | `marker_area` (`src/geometry.jl`) |
| $V_\mathrm{3D}, \Delta M$ | Integrated 3-D spherical volume ($\frac{4}{3}\pi R^3$) and 3-D mass or volatile increment | $\text{m}^3$, $\text{kg}$ | `src/geometry.jl`, `src/simulation/steps/accrete.jl` |
| $\rho_m, \Delta C_m$ | Marker material density and marker composition increment | $\text{kg/m}^3$, dimensionless | `src/particles.jl`, `src/simulation/steps/accrete.jl` |
| $w_F, w_P, m_F$ | Cell-face weight, cell-centre weight, and spherical flow face multiplier ($w_F / w_P$) | $\text{m}$, $\text{m}$, dimensionless | `geometry.spherical_flow` (`src/config.jl`), `src/numerics/stokes_darcy.jl` |
| $M(r)$ | Enclosed 3-D spherical shell mass inside radius $r$ | $\text{kg}$ | `solve_gravity!` (`src/simulation/steps/solve_gravity.jl`) |

---

## Standard Abbreviations

| Abbreviation | Meaning |
|:---|:---|
| **CAI** | Calcium-Aluminium-rich Inclusion, the earliest dated refractory solids in the Solar System that set $t = 0$ for short-lived radionuclide decay. |
| **IW** | Iron-Wüstite oxygen fugacity buffer representing chemical equilibrium between metallic iron ($\mathrm{Fe}$) and wüstite ($\mathrm{FeO}$). |
| **MIC** | Marker-in-Cell method pairing Lagrangian material particles with an Eulerian finite-difference grid. |
| **PARDISO** | Parallel Direct Sparse Solver (`MKL_jll` 64-bit `:mkl_pardiso` option for shared-memory multi-threaded Stokes-Darcy and thermal linear solves). |
| **QFM** | Quartz-Fayalite-Magnetite silicate-oxide oxygen fugacity reference buffer. |
| **RK4** | Fourth-order Runge-Kutta explicit trajectory integrator used for Lagrangian marker advection. |
| **UMFPACK** | Unsymmetric MultiFrontal sparse direct LU solver (`:umfpack`, default direct linear solver). |
| **XUV** | Extreme-ultraviolet stellar irradiation driving energy-limited photo-evaporative atmospheric escape. |
