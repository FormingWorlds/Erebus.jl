# Ice Fusion, Serpentine Reactions, and Hydrothermal Convection

How does water alter a warming planetesimal, and how does liquid pore water circulate through the rock?
This chapter covers the hydrous interior physics of Epoch II (see [Model Overview](model_overview.md)): $273\;\text{K}$ pore-ice fusion, Darcy percolation and hydrothermal convection, reversible olivine-serpentine reactions, tensile hydrofracturing, and surface venting.

Coupled conservation equations appear in [Governing Equations](governing_equations.md).
Dry cold pressing and Arrhenius sintering (`porosity.model = :henke2012`, mutually exclusive with pore water) appear in [Porosity: Cold Pressing & Hot Sintering](porosity_sintering.md).

---

## Pore-Ice Melting and Pore-Fluid Rheology

### Conservative Pore-Ice Fusion at 273 K

How does melting pore ice buffer interior temperatures near $273\;\text{K}$ while conserving thermal energy?
The short answer: `Erebus.jl` ramps liquid water fraction linearly over a $2\;\text{K}$ window above $273.0\;\text{K}$ and evaluates the exact step-integrated enthalpy difference on pressure nodes, backed by a positive implicit slope so stepping through the full window absorbs the exact latent heat of ice fusion ([Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

When `thermodynamics.ice_latent_heat = true` (default `true`, skipped under `porosity.model = :henke2012`), pore ice melts over $[T_\mathrm{melt}, T_\mathrm{melt} + \Delta T_\mathrm{ice}]$, where $T_\mathrm{melt} = 273.0\;\text{K}$ (`thermodynamics.tmfluidphase`) and $\Delta T_\mathrm{ice} = 2.0\;\text{K}$ (`thermodynamics.dT_ice`).
Liquid pore-water fraction $f_\mathrm{liq}(T)$ and cell-centre fusion enthalpy rate $Q_\mathrm{ice}$ in $\text{W/m}^3$ over step $\Delta t$ in $\text{s}$ are:

$$f_\mathrm{liq}(T) = \mathrm{clamp}\!\left(\frac{T - T_\mathrm{melt}}{\Delta T_\mathrm{ice}},\,0,\,1\right), \qquad Q_\mathrm{ice} = -\phi_\mathrm{rock}^n \rho_\mathrm{ice} L_f \frac{f_\mathrm{liq}(T^{n+1}) - f_\mathrm{liq}(T^n)}{\Delta t}$$

Here $\phi_\mathrm{rock}^n$ is rock-marker P-node porosity, $\rho_\mathrm{ice}$ in $\text{kg/m}^3$ is `thermodynamics.rho_ice` (default $1000\;\text{kg/m}^3$ to match liquid water density and conserve pore-water mass during melting; set $917\;\text{kg/m}^3$ for crystalline ice density), and $L_f = 3.3355\times 10^5\;\text{J/kg}$ is `thermodynamics.Lᶠ`.
At $\phi_\mathrm{rock}^n = 0.20$, complete melting absorbs $0.20 \times 1000 \times 3.3355\times 10^5 = 6.671\times 10^7\;\text{J/m}^3$.
Each outer pass adds linearized heat capacity $C_\mathrm{ice} = \phi_\mathrm{rock}^n\rho_\mathrm{ice}L_f/\Delta T_\mathrm{ice} \ge 0$ in $\text{J/(m}^3\cdot\text{K)}$ inside (or stepping over) the melting band and $C_\mathrm{ice} = 0$ outside it.

**Where this is checked.** `test/test_energy_balance.jl` and [Ice, Hydration & Dehydration](../validation/ice_hydration.md) test multi-step melting, freezing, and $273\;\text{K}$ thermal plateaus.

### Temperature-Dependent Pore-Water Viscosity and Thermal Buoyancy

How do freezing and hydrothermal heating change pore-water mobility and buoyancy?
The short answer: below $273.0\;\text{K}$ pore water freezes into an immobile high-viscosity ice state.
Above $273.0\;\text{K}$, liquid-water viscosity drops exponentially via an Arrhenius law (Eqs. 2.10 and 2.11 of [Hubmann, 2022](../reference/bibliography.md#Primary-References)), and thermal expansion lowers fluid density to drive buoyant Darcy plumes ([Travis and Schubert, 2005](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

In `compute_fluid_viscosity`, sticky-air markers (`tm >= 3`) return `eta_air` ($10^{-3}\;\text{Pa}\cdot\text{s}$) first.
For rock markers (`tm < 3`), non-finite temperatures or sub-freezing temperatures ($T \le T_\mathrm{melt}$) return immobilized ice viscosity $\eta_\mathrm{ice}$ (`materials.etafluidm[tm]`, default $10^{12}\;\text{Pa}\cdot\text{s}$).
For liquid pore water ($T > T_\mathrm{melt}$), `:constant` mode (or $E_a \le 0$) returns unclamped $\eta_{f0}$, whereas default `:arrhenius` mode (`thermodynamics.fluid_viscosity_mode`, throwing `ArgumentError` on unknown symbols) evaluates:

$$\eta_f(T) = \mathrm{clamp}\!\left(\eta_{f0}\exp\!\left[\frac{E_a}{R_\mathrm{gas}}\left(\frac{1}{T} - \frac{1}{T_0}\right)\right],\,\eta_\min,\,\eta_\max\right)$$

Defaults are $\eta_{f0} = 1.0\times 10^{-3}\;\text{Pa}\cdot\text{s}$ at $T_0 = 293.15\;\text{K}$, activation energy $E_a = 15.0\;\text{kJ/mol}$, gas constant $R_\mathrm{gas} = 8.31446\;\text{J/(mol}\cdot\text{K)}$, floor $\eta_\min = 10^{-5}\;\text{Pa}\cdot\text{s}$, and ceiling $\eta_\max = 10^{12}\;\text{Pa}\cdot\text{s}$.
Relative to $293.15\;\text{K}$, fluid mobility $\eta_{f0}/\eta_f(T)$ reaches $5\times$ near $400\;\text{K}$, $23\times$ at $600\;\text{K}$, and $29\times$ near water's $647\;\text{K}$ critical point.
Compared against IAPWS/NIST liquid-water reference data, the Arrhenius curve tracks sub-boiling viscosity to $13\%$, underestimates viscosity by $29\%$ to $43\%$ from $470$ to $570\;\text{K}$, and hits the supercritical mobility cap $\eta_{f0}/\eta_\min = 100\times$ near $1165\;\text{K}$ ([Fluid Viscosity Benchmark](../reference/benchmarks/fluid_viscosity.md)).
Thermal buoyancy uses $\rho_f(T) = \rho_{f0}\max(0.1, 1 - \alpha_f(T - T_\mathrm{melt}))$ (`compute_rhofluid`), driving hydrothermal circulation recorded by chondrite oxygen isotopes ([Young et al., 1999](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

**Where this is checked.** `test/test_physics.jl` and [Hydrothermal Convection & Spherical Cell Flow](../validation/hydrothermal_flow.md).

---

## Reversible Serpentine Hydration and Dehydration

### Phase Equilibrium, Clapeyron Slope, and Pore-Water Ceiling

When does liquid pore water hydrate anhydrous olivine into serpentine, and at what temperature does serpentine break back down?
The short answer: exothermic hydration begins once pore ice finishes melting and stops when free pore water reaches a residual porosity floor.
Endothermic dehydration occurs along a pressure-dependent Clapeyron phase boundary $T_\mathrm{dehyd}(P_f)$ ([Grimm and McSween, 1989](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Ulmer and Trommsdorff, 1995](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

Forward hydration of anhydrous silicate ($\mathrm{D_{sil}} + \mathrm{H_2O} \to \mathrm{W_{sil}}$) requires liquid water above $T_\mathrm{hyd,min} = T_\mathrm{melt} + \Delta T_\mathrm{ice}$ when `thermodynamics.ice_latent_heat = true` ($T_\mathrm{melt}$ when `false`).
Available marker water limits wet silicate molar fraction $X_W^s \in [0, 1]$ ($X_D^s = 1 - X_W^s$) at the compile-time porosity floor $\phi_{\min,0} = 10^{-4}$ (`src/constants.jl`, matching default `poroelasticity.phimin`, with $\xi_\min = \phi_{\min,0}/(1 - \phi_{\min,0})$):

$$X_{W,\max}^s = \frac{(X_{\mathrm{H_2O}}^t / X_D^t)V_{\mathrm{H_2O}} - \xi_\min V_D^s}{V_{\mathrm{H_2O}} + \xi_\min(V_W^s - V_D^s)}$$

Here $X_{\mathrm{H_2O}}^t$ and $X_D^t$ are bulk molar fractions and $V_{\mathrm{H_2O}}, V_D^s, V_W^s$ in $\text{m}^3/\text{mol}$ are phase molar volumes from $\rho_D^s = 3300$, $\rho_W^s = 2600$, and $\rho_f^0 = 1000\;\text{kg/m}^3$.
Dehydration equilibrium temperature $T_\mathrm{dehyd}(P_f)$ in $\text{K}$ shifts linearly with pore pressure $P_f$ ([Gerya, 2019](../reference/bibliography.md#Primary-References)):

$$T_\mathrm{dehyd}(P_f) = \frac{\Delta H_{WD} + P_f\Delta V_{WD}}{\Delta S_{WD}}$$

With `reaction.delta_H` $= \Delta H_{WD} = 40\;\text{kJ/mol}$, `reaction.delta_S` $= \Delta S_{WD} = 60\;\text{J/(mol}\cdot\text{K)}$ ($T_\mathrm{dehyd}(0) \approx 667\;\text{K}$; set `delta_H`/`delta_S` for $773\;\text{K}$ in [Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)), and $\Delta V_{WD} = +1.296\times 10^{-6}\;\text{m}^3/\text{mol}$, the Clapeyron slope is $\mathrm{d}T_\mathrm{dehyd}/\mathrm{d}P_f \approx +2.2\times 10^{-8}\;\text{K/Pa}$ (using liquid $\rho_f^0$ even below water's $22.064\;\text{MPa}$ critical pressure).
Equilibrium $X_{W,\mathrm{eq}}^s = 1/(1 + \exp(-\Delta G_{WD}^\circ/(R_\mathrm{gas}T)))$ uses default `:univariant` mode (`reaction.equilibrium_mode`), where $\Delta G_{WD}^\circ = 4 R_\mathrm{gas}T(T_\mathrm{dehyd}(P_f) - T)/\Delta T_\mathrm{dehyd}$ (`reaction.dT_dehydration = 10.0 K`, spanning $X_W^s \approx 0.98 \to 0.02$ over $T_\mathrm{dehyd} \mp \Delta T_\mathrm{dehyd}$, a $20\;\text{K}$ window), or `:solid_solution` mode ($\Delta G_{WD}^\circ = \Delta H_{WD} - T\Delta S_{WD} + P_f\Delta V_{WD}$, used by `configs/hydrothermal_reaction_*.toml` with `ice_latent_heat = false`).

**Where this is checked.** `test/test_reaction_pathways.jl`, [Ice, Hydration & Dehydration](../validation/ice_hydration.md), and [Hydrothermal Reactions Benchmark](../reference/benchmarks/hydrothermal_reactions.md).

### Kinetic Relaxation Modes and Coupled Enthalpy-Volume Rates

How fast do hydration and dehydration approach chemical equilibrium, and how do they exchange heat and volume with the grid?
The short answer: selectable kinetic timescales relax marker log-odds composition toward equilibrium during each outer pass, generating conservative solid mass transfer $\Gamma_\mathrm{mass}$, latent heat $\mathrm{DHP}$, and coupled solid/fluid continuity sources `DMP` and `DQPF`.

Settings `reaction.hydration_mode` (default `1`, Gaussian) and `reaction.dehydration_mode` (default `2`, pseudo-Arrhenius; [Bland and Travis, 2017](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)) select relaxation time $\Delta t_r$ in $\text{s}$ alongside mode `3` (Arrhenius; [Travis et al., 2018](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)) and mode `9` (constant `dtreaction_hydration = 1e10 s`, `dtreaction_dehydration = 1e8 s`; full parameters in [Configuration Schema](../reference/config_schema.md)).
Between step-start state $0$ and reacted state $1$ at fixed parcel mass, bulk density ratio $RV = \rho_{\mathrm{bulk},1}/\rho_{\mathrm{bulk},0}$ sets solid mass loss rate $\Gamma_\mathrm{mass}$ in $\text{kg/(m}^3\cdot\text{s)}$ and reaction enthalpy $\mathrm{DHP}$ in $\text{W/m}^3$:

$$\Gamma_\mathrm{mass} = \frac{\rho_0^s(1 - \phi_0)RV - \rho_1^s(1 - \phi_1)}{\Delta t}, \qquad \mathrm{DHP} = -\Gamma_\mathrm{mass}\frac{\Delta H_{WD}}{M_{\mathrm{H_2O}}}$$

When $X_W^s$ is unchanged, $\mathrm{DHP} = 0$.
The reaction fluid rate $\mathrm{DQPF} = +\Gamma_\mathrm{mass}/\rho_f^0$ always populates the `DQPF` grid (feeding the reaction $\Delta t$ limiter and Stokes-skip condition 5).
With `reaction.fluid_overpressure_coupling = true` (default), solid continuity receives $\mathrm{DMP} = -\Gamma_\mathrm{mass}/\rho_1^s$ and Darcy fluid continuity receives $\mathrm{DQPF}$; when `false`, `DMP = (1 - RV)/\Delta t` and the Darcy continuity row omits `DQPF` ([Dehydration-Darcy Coupling Benchmark](../reference/benchmarks/dehydration_darcy_coupling.md)).
Outer passes add non-negative $C_\mathrm{rxn}(T^{(k+1)} - T^{(k)})/\Delta t$ until residuals drop below `reaction.tkerrmax` ($10^{-3}\;\text{K}$).

**Where this is checked.** `test/test_reaction_pathways.jl`, `test/test_stefan_benchmark.jl`, and [Ice, Hydration & Dehydration](../validation/ice_hydration.md).

---

## Permeability, Poroelastic Consolidation, and Hydrofracturing

### Kozeny-Carman Permeability and Terzaghi Consolidation

How do rock porosity and poroelastic storage govern pore-pressure diffusion?
The short answer: matrix permeability increases cubically with porosity via the Kozeny-Carman law, and coupling Darcy flow to Biot poroelastic compressibility produces diffusive Terzaghi pore-pressure relaxation ([Carman, 1937](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Terzaghi, 1925](../reference/bibliography.md#Primary-References); [Wang, 2000](../reference/bibliography.md#Primary-References)).

In `kphi`, rock permeability $k(\phi)$ in $\text{m}^2$ scales from reference permeability $k_{\phi 0}$ (`materials.kphim0`) at reference porosity $\phi_0 = 0.20$:

$$k(\phi) = k_{\phi 0}\left(\frac{\phi}{\phi_0}\right)^3\left(\frac{1 - \phi_0}{1 - \phi}\right)^2$$

Passing $\phi < 0$ or $\phi \ge 1$ throws `DomainError` ($k(0) = 0$, $k(\phi_0) = k_{\phi 0}$, strictly increasing on $(0, 1)$).
In a 1-D saturated porous column with drained compressibility $\beta_d$, Biot-Willis coefficient $K_\mathrm{BW}$, and Skempton coefficient $B$, excess pore pressure diffuses via $\partial_t P_f = c_v \partial_{yy} P_f$ with consolidation diffusivity:

$$c_v = \frac{k(\phi)}{\eta_f S}, \qquad S = \frac{\beta_d K_\mathrm{BW}}{B}$$

**Where this is checked.** `test/test_physics.jl`, `test/test_numerics.jl`, [Spherical Pressure Diffusion](../validation/spherical_pressure_diffusion.md), [Permeability Benchmark](../reference/benchmarks/permeability.md), and [Terzaghi Consolidation Benchmark](../reference/benchmarks/terzaghi_consolidation.md).

### Tensile Hydrofracture Regularization and Surface Venting

What happens when rapid dehydration or heating raises pore pressure past the tensile strength of the rock?
The short answer: when `poroelasticity.hydrofracture = true` (default `false`) and tensile fluid overpressure satisfies $-P_\mathrm{eff} - \sigma_t > 0$, `Erebus.jl` boosts Darcy permeability up to a ceiling $k_\max$ using an optional $C^1$ quadratic onset ramp and resistance under-relaxation, routing fluid outward to surface vents.

At each Darcy face, basic-node tensile strength `grids.TEN` (`materials.tenssolidm`, default $6\times 10^7\;\text{Pa}$, filled with $10^7\;\text{Pa}$ on empty nodes) sets $\sigma_t$ against face Terzaghi pressure $P_\mathrm{eff} = P_t - P_f$.
For normalized overpressure $x = (-P_\mathrm{eff} - \sigma_t)/\sigma_t$ and ramp width $\delta \in [0, 1]$ (`poroelasticity.ramp_width`, default $0.0$), `hydrofracture_overpressure_ramp` evaluates:

$$s(x; \delta) = \begin{cases} 0, & x \le 0 \\ x^2/(2\delta), & 0 < x < \delta \\ x - \delta/2, & x \ge \delta \end{cases}, \qquad k_\phi^\mathrm{eff} = \min\!\left(\max\!\left(k_\phi\left[1 + \kappa_\mathrm{frac}\,s(x;\delta)^\gamma\right],\,k_\phi\right),\,\max(k_\phi, k_\max)\right)$$

Defaults are $\kappa_\mathrm{frac} = 10^3$ (`kappa_frac`), $\gamma = 1.0$ (`gamma_frac`), and $k_\max = 10^{-9}\;\text{m}^2$ (`k_frac_max`, with resistance floor `rx_floor_prefactor / k_frac_max` $= 10^4\;\text{Pa}\cdot\text{s/m}^2$).
For $\delta > 0$ and $\gamma > 0.5$, $k_\phi^\mathrm{eff}$ is $C^1$-smooth at $x = 0$ (with linear asymptotic offset $-\kappa_\mathrm{frac}\delta/2$ at $\gamma = 1$), while plastic Darcy resistance relaxes via $r^{(k)} = \theta r_\mathrm{target}^{(k)} + (1 - \theta)r^{(k-1)}$ (`poroelasticity.theta_frac` $= \theta \in (0, 1]$, default $1.0$, error decaying as $(1 - \theta)^k$; $\delta = 0, \theta = 1$ recovers the unregularized threshold bitwise).

At the planetary surface, outward Darcy venting (`venting.mode = :darcy_sink` by default, or `:hydrofracture_gated`) drains pore water subject to $S_\max = \max(0, \phi - \phi_\min)/\Delta t$ and combines additively with drained mineral volatiles ($m_{\mathrm{H_2O}} = m_\mathrm{pore} + m_\mathrm{mineral}$) without double-counting before equilibrium C-H-N-O-S speciation ([Degassing & Cold Venting](degassing_and_venting.md)).

**Where this is checked.** `test/test_hydrofracture_stability.jl`, `test/test_hydrofracture_venting.jl`, and `test/test_dehydration_darcy_coupling.jl`.

---

## Subgrid Rayleigh-Darcy and Free-Fluid Hydrothermal Convection

### Porous Rayleigh-Darcy and Open-Water Rayleigh Scaling

How does `Erebus.jl` capture convective heat transport when hydrothermal plumes are narrower than the grid cell size $\Delta x$?
The short answer: when `hydrothermal.active = true` (default `false`), `Erebus.jl` multiplies marker conductive conductivity $k_\mathrm{cond}$ by a Nusselt number $Nu$ that blends linear porous Rayleigh-Darcy scaling at low porosity with turbulent $Ra^{1/3}$ boundary-layer scaling in high-porosity slurries and oceans.

Using `[hydrothermal]` fluid parameters (`rho_fluid_ref = 1000 kg/m^3`, `alpha_fluid = 2e-4 K^-1`, `T_surface_ref = 273.15 K`, `cp_fluid = 4184 J/(kg K)`, and `k_fluid_ref = 0.6 W/(m K)`, distinct from `materials.kfluidm = 50`), `compute_fluid_viscosity` references $\mu_f$ to `mu_fluid_ref = 1e-3 Pa s` at `T_surface_ref = 273.15 K` (giving $0.637\;\text{mPa}\cdot\text{s}$ at $293.15\;\text{K}$).
With $\Delta T = \max(0, T - T_{\mathrm{surface\_ref}})$ over layer thickness $H$, porous Rayleigh-Darcy number $Ra_m$ and free-fluid Rayleigh number $Ra$ are ([Horton and Rogers, 1945](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Lapwood, 1948](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Kraichnan, 1962](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Howard, 1966](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)):

$$Ra_m = \frac{\rho_f^2 c_{p,f} g \alpha_f K \Delta T H}{\mu_f k_\mathrm{cond}}, \qquad Ra = \frac{\rho_f^2 c_{p,f} g \alpha_f \Delta T H^3}{\mu_f k_{f,\mathrm{ref}}}$$

Below critical thresholds $Ra_{m,\mathrm{crit}} = 4\pi^2 \approx 39.4784$ and $Ra_\mathrm{crit} = 1100.0$, $Nu_\mathrm{porous} = 1$ and $Nu_\mathrm{free} = 1$; above onset ([Elder, 1967](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Turcotte and Schubert, 2014](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)):

$$Nu_\mathrm{porous} = 1 + c_\mathrm{porous}\left(\frac{Ra_m}{Ra_{m,\mathrm{crit}}} - 1\right), \qquad Nu_\mathrm{free} = \max\!\left(1,\,c_\mathrm{free}\,Ra^{1/3}\right)$$

Defaults are $c_\mathrm{porous} = 1.0$ and $c_\mathrm{free} = 0.088$.
For $\phi \in [\phi_\mathrm{start}, \phi_\mathrm{end}] = [0.30, 0.70]$, cubic smoothstep $w_\phi = \xi^2(3 - 2\xi)$ with $\xi = \mathrm{clamp}((\phi - \phi_\mathrm{start})/(\phi_\mathrm{end} - \phi_\mathrm{start}), 0, 1)$ blends $\log_{10} Nu = (1 - w_\phi)\log_{10} Nu_\mathrm{porous} + w_\phi\log_{10} Nu_\mathrm{free}$ with $C^1$ endpoint continuity.

**Where this is checked.** `test/test_hydrothermal_convection.jl` tests critical thresholds, smoothstep $C^1$ continuity, and `DomainError` bounds.

### Radial Gravity, Cell-Péclet Damping, and Marker Conductivity Memory

How does the subgrid closure avoid singularities at $r = 0$, double-counting resolved Darcy plumes, or oscillating between time steps?
The short answer: local radial gravity vanishes smoothly at the planetesimal centre.
A cell-Péclet weight turns off the subgrid boost wherever the staggered grid already resolves Darcy advection, and per-marker memory `k_hydro_m` under-relaxes conductivity between steps ([Hydrothermal Convection Benchmark](../reference/benchmarks/hydrothermal_convection.md)).

Five physical regularizations govern effective marker conductivity $k_\mathrm{eff}$:
1. **Dynamic radial gravity (`dynamic_gravity = true`).** Scales surface gravity $g_\mathrm{surf} = G M_\mathrm{planet}/R_\mathrm{planet}^2$ (falling back to `hydrothermal.gravity = 0.5 m/s^2`) linearly inside the body, $g(r) = g_\mathrm{surf}(r/R_\mathrm{planet})$ for $r \le R_\mathrm{planet}$ and $g_\mathrm{surf}(R_\mathrm{planet}/r)^2$ for $r > R_\mathrm{planet}$, so $g(0) = 0$ and $Ra_m, Ra \to 0$ smoothly at the centre.
2. **Dynamic aquifer thickness (`dynamic_layer_depth = true`).** Clamps $H_\mathrm{eff} = \mathrm{clamp}(R_\mathrm{planet} - R_\mathrm{base}, H_{\mathrm{layer\_min}}, H_\mathrm{layer})$ (`[100 m, 10000 m]`) above segregated metallic core radius $R_\mathrm{base} = r_\mathrm{core}$ (returning $H_{\mathrm{layer\_min}}$ for $r \le R_\mathrm{base}$).
3. **Near-surface thermal ramp.** Quadratic weight $w_{T,\mathrm{hyd}} = \mathrm{clamp}(\Delta T/\Delta T_{\min,\mathrm{hyd}}, 0, 1)^2$ (`hydrothermal.dT_min = 5.0 K`) sets $Nu_\mathrm{ramped} = 10^{w_{T,\mathrm{hyd}}\log_{10} Nu}$ and $k_\mathrm{target} = \max(k_\mathrm{cond}, \mathrm{clamp}(Nu_\mathrm{ramped} k_\mathrm{cond}, k_\mathrm{floor}, k_\mathrm{cutoff}))$ (`[1e-3, 1e6] W/(m K)`).
4. **Cell-Péclet damping.** With `dynamic_peclet = true` and `resolution_weighting = true`, resolved Darcy flux magnitude $|\mathbf{q}_D|$ forms $Pe_\mathrm{cell} = |\mathbf{q}_D|\min(\Delta x, \Delta y)\rho_f c_{p,f}/k_\mathrm{cond}$ and damps $k^\dagger = (1 - w_\mathrm{res})k_\mathrm{target} + w_\mathrm{res} k_\mathrm{cond}$ via $w_\mathrm{res} = \mathrm{clamp}(Pe_\mathrm{cell}/Pe_\mathrm{crit}, 0, 1)$ (`Pe_crit = 2.0`).
5. **Separate hydrothermal marker memory (`k_hydro_m`).** Relaxes $k_\mathrm{eff} = (1 - \gamma)k_\mathrm{prev} + \gamma k^\dagger$ (`hydrothermal.picard_damping = 0.5`) from $k_\mathrm{prev} = k_{\mathrm{hydro},m} k_\mathrm{cond}$ ($k_\mathrm{cond}$ on first pass), resetting `k_hydro_m = 0` whenever convection deactivates ($T \le T_\mathrm{melt}$, $T \le T_{\mathrm{surface\_ref}}$, $r_m \le r_\mathrm{core}$, `tm >= 3`, $\phi = 0$, $g = 0$, or `hydrothermal.active = false`) so magma-ocean soft turbulence never leaks into hydrothermal memory.

**Where this is checked.** [Hydrothermal Convection & Spherical Cell Flow](../validation/hydrothermal_flow.md) and `test/test_hydrothermal_convection.jl`.
