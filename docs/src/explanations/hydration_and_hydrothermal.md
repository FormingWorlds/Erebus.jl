# Ice Fusion, Serpentine Reactions, and Hydrothermal Convection

Accreted water ice buffers early radiogenic warming while it melts near 273 K.
Liquid pore water then hydrates anhydrous olivine and pyroxene into hydrous serpentine minerals and carries heat outward through porous rock by buoyant Darcy flow.
This chapter covers five coupled hydrous interior processes ([Model Overview](model_overview.md)):
- Conservative pore-ice melting and thermally activated liquid-water viscosity.
- Reversible olivine-serpentine hydration and dehydration reactions.
- Kozeny-Carman porous permeability and Terzaghi pore-pressure consolidation.
- Tensile hydrofracture permeability opening and surface drainage.
- Subgrid Rayleigh-Darcy and open-water hydrothermal heat transport.

Coupled conservation laws appear in [Governing Equations](governing_equations.md), and dry cold pressing and hot sintering (mutually exclusive with liquid pore water) appear in [Porosity: Cold Pressing & Hot Sintering](porosity_sintering.md).

---

## Pore-Ice Melting and Pore-Fluid Rheology

### Conservative Pore-Ice Fusion at 273 K

Melting pore ice buffers early interior temperatures near 273 K by absorbing latent heat over a narrow 2 K phase-change window ([Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
Rather than relying on an explicit heat-capacity spike that a large time step could step past, the thermal solver evaluates the exact step-integrated fusion enthalpy difference on cell centers alongside a positive implicit heat-capacity slope:

$$Q_\mathrm{ice} = -\phi_\mathrm{rock}^n \rho_\mathrm{ice} L_f \frac{f_\mathrm{liq}(T^{n+1}) - f_\mathrm{liq}(T^n)}{\Delta t}$$

Here $Q_\mathrm{ice}$ is the volumetric latent heat sink in $\text{W/m}^3$, $\phi_\mathrm{rock}^n$ is the rock pore volume fraction, $\rho_\mathrm{ice}$ is the pore-ice density in $\text{kg/m}^3$, $L_f$ is the specific latent heat of water-ice fusion in J/kg, and $f_\mathrm{liq}(T) \in [0, 1]$ is the liquid water fraction within the melting ramp.
At 20 % porosity, melting pore ice absorbs $6.67\times 10^7\;\text{J/m}^3$ regardless of time-step size.

!!! details "Melting window parameters and implicit linearization"
    With `thermodynamics.ice_latent_heat = true` (default `true`, skipped under `porosity.model = :henke2012`; [Configuration Schema](../reference/config_schema.md#thermodynamics)), $f_\mathrm{liq}(T) = \mathrm{clamp}((T - T_\mathrm{melt})/\Delta T_\mathrm{ice}, 0, 1)$ over $T_\mathrm{melt} = 273.0\;\text{K}$ (`thermodynamics.tmfluidphase`) and $\Delta T_\mathrm{ice} = 2.0\;\text{K}$ (`thermodynamics.dT_ice`).
    Defaults are `thermodynamics.rho_ice = 1000.0 kg/m^3` (matching liquid water to conserve pore-water mass; set `917.0 kg/m^3` for crystalline ice) and `Lᶠ = 3.3355e5 J/kg`, adding implicit slope $C_\mathrm{ice} = \phi_\mathrm{rock}^n\rho_\mathrm{ice}L_f/\Delta T_\mathrm{ice} \ge 0$ inside or spanning the melting band.

**Where this is checked.** `test/test_energy_balance.jl` and [Ice, Hydration & Dehydration](../validation/ice_hydration.md).

### Temperature-Dependent Pore-Water Viscosity and Thermal Buoyancy

Below 273 K, frozen pore ice is assigned a high solid-like viscosity ($10^{12}\;\text{Pa}\cdot\text{s}$) that shuts off Darcy percolation.
Once melted above 273 K, liquid water thins exponentially with temperature under an Arrhenius activation law ([Hubmann, 2022](../reference/bibliography.md#Primary-References)) while thermal expansion lowers water density, driving buoyant hydrothermal plumes ([Young et al., 1999](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Travis and Schubert, 2005](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)):

$$\eta_f(T) = \mathrm{clamp}\!\left(\eta_{f0}\exp\!\left[\frac{E_a}{R_\mathrm{gas}}\left(\frac{1}{T} - \frac{1}{T_0}\right)\right],\,\eta_\min,\,\eta_\max\right)$$

Here $\eta_{f0}$ is reference water viscosity at $T_0 = 293.15\;\text{K}$ ($10^{-3}\;\text{Pa}\cdot\text{s}$), $E_a$ is the viscous activation energy (15 kJ/mol), and $R_\mathrm{gas}$ is the universal gas constant.
Under this Arrhenius law, warming pore water from 293 K to 600 K increases its hydraulic mobility about 23-fold.

!!! details "Viscosity clamps, NIST accuracy bounds, and thermal fluid buoyancy"
    In `compute_fluid_viscosity`, sticky-air markers (`tm >= 3`) return `eta_air = 1e-3 Pa s`, subfreezing rock markers (`tm < 3`, $T \le T_\mathrm{melt}$) return `materials.etafluidm[tm]` ($10^{12}\;\text{Pa}\cdot\text{s}$), `:constant` mode returns $\eta_{f0}$, and default `thermodynamics.fluid_viscosity_mode = :arrhenius` clamps within $[\eta_\min, \eta_\max] = [10^{-5}, 10^{12}]\;\text{Pa}\cdot\text{s}$ (`test/test_physics.jl`).
    Mobility $\eta_{f0}/\eta_f(T)$ reaches $5\times$ at 400 K, $23\times$ at 600 K, and $29\times$ at 647 K (tracking sub-boiling IAPWS/NIST water within 13 %, underestimating 470 to 570 K viscosity by 29 % to 43 %, and hitting the $100\times$ floor near 1165 K in `scripts/generate_viscosity_benchmark.py`).
    Fluid buoyancy (`compute_rhofluid`) evaluates $\rho_f(T) = \rho_{f0}\max(0.1, 1 - \alpha_f(T - T_\mathrm{melt}))$.

**Where this is checked.** `test/test_physics.jl` and [Hydrothermal Convection & Spherical Cell Flow](../validation/hydrothermal_flow.md).

---

## Reversible Serpentine Hydration and Dehydration

### Phase Equilibrium, Clapeyron Slope, and Pore-Water Ceiling

Exothermic hydration of dry silicate minerals begins as soon as pore ice finishes melting and continues until either all anhydrous silicate converts to serpentine or free pore water drops to the residual porosity floor.
When interior temperatures later climb above roughly 667 K, endothermic serpentine dehydration reverses the reaction along a pressure-dependent Clapeyron boundary, releasing bound structural water back into the pore network ([Grimm and McSween, 1989](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Ulmer and Trommsdorff, 1995](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Gerya, 2019](../reference/bibliography.md#Primary-References)):

$$T_\mathrm{dehyd}(P_f) = \frac{\Delta H_{WD} + P_f\Delta V_{WD}}{\Delta S_{WD}}$$

Here $T_\mathrm{dehyd}$ is the equilibrium dehydration temperature in K, $P_f$ is pore-fluid pressure in Pa, and $\Delta H_{WD}$, $\Delta S_{WD}$, and $\Delta V_{WD}$ are the molar enthalpy, entropy, and volume changes of dehydration.

!!! details "Molar volume ceiling and univariant versus solid-solution equilibrium modes"
    Forward hydration ($\mathrm{D_{sil}} + \mathrm{H_2O} \to \mathrm{W_{sil}}$) requires $T > T_\mathrm{melt} + \Delta T_\mathrm{ice}$ when `ice_latent_heat = true` ($T_\mathrm{melt}$ otherwise) and caps wet silicate molar fraction $X_W^s \in [0, 1]$ at $X_{W,\max}^s = [(X_{\mathrm{H_2O}}^t/X_D^t)V_{\mathrm{H_2O}} - \xi_\min V_D^s]/[V_{\mathrm{H_2O}} + \xi_\min(V_W^s - V_D^s)]$ using floor $\phi_{\min,0} = 10^{-4}$ ($\xi_\min = \phi_{\min,0}/[1 - \phi_{\min,0}]$) and densities $\rho_D^s = 3300$, $\rho_W^s = 2600$, and $\rho_f^0 = 1000\;\text{kg/m}^3$.

    Defaults `reaction.delta_H = 40000.0 J/mol` (`40 kJ/mol` schematic wet-to-dry silicate dehydration enthalpy; [Gerya, 2019](../reference/bibliography.md#Primary-References), Chapter 16), `reaction.delta_S = 60 J/(mol K)` ($T_\mathrm{dehyd}(0) \approx 667\;\text{K}$), and $\Delta V_{WD} = +1.296\times 10^{-6}\;\text{m}^3/\text{mol}$ give Clapeyron slope $+2.2\times 10^{-8}\;\text{K/Pa}$.
    Equilibrium $X_{W,\mathrm{eq}}^s = [1 + \exp(-\Delta G_{WD}^\circ/[R_\mathrm{gas}T])]^{-1}$ uses default `reaction.equilibrium_mode = :univariant` with $\Delta G_{WD}^\circ = 4 R_\mathrm{gas}T(T_\mathrm{dehyd}(P_f) - T)/\Delta T_\mathrm{dehyd}$ (`dT_dehydration = 10.0 K`) or `:solid_solution` with $\Delta G_{WD}^\circ = \Delta H_{WD} - T\Delta S_{WD} + P_f\Delta V_{WD}$.

**Where this is checked.** `test/test_reaction_pathways.jl` and [Ice, Hydration & Dehydration](../validation/ice_hydration.md).

### Kinetic Relaxation Modes and Coupled Enthalpy-Volume Rates

During each outer thermochemical pass, marker hydration fractions relax toward equilibrium over a temperature-dependent kinetic timescale ([Bland and Travis, 2017](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Travis et al., 2018](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
Converting dense anhydrous olivine ($3300\;\text{kg/m}^3$) and pore water into lower-density serpentine ($2600\;\text{kg/m}^3$) exchanges mass between solid grains and pore fluid while releasing or absorbing reaction enthalpy:

$$\mathrm{DHP} = -\Gamma_\mathrm{mass}\frac{\Delta H_{WD}}{M_{\mathrm{H_2O}}}$$

Here $\Gamma_\mathrm{mass}$ is the net solid mass-loss rate into released pore water in $\text{kg/(m}^3\cdot\text{s)}$ (negative during exothermic hydration, positive during endothermic dehydration), $M_{\mathrm{H_2O}}$ is the molar mass of water, and $\mathrm{DHP}$ is the volumetric thermal source in $\text{W/m}^3$.
Simultaneously, the released water feeds the Darcy fluid continuity equation so rapid serpentine breakdown generates pore-fluid overpressures.

!!! details "Kinetic mode indices, continuity source coupling, and reaction step bound"
    Settings `reaction.hydration_mode` (default `1`, Gaussian) and `reaction.dehydration_mode` (default `2`, pseudo-Arrhenius) select kinetic timescales alongside mode `3` (Arrhenius) and mode `9` (constant `1e10 s` / `1e8 s`; [Configuration Schema](../reference/config_schema.md#reaction)).
    From bulk density ratio $RV = \rho_{\mathrm{bulk},1}/\rho_{\mathrm{bulk},0}$ over step $\Delta t$, $\Gamma_\mathrm{mass} = [\rho_0^s(1 - \phi_0)RV - \rho_1^s(1 - \phi_1)]/\Delta t$ and fluid release rate $\mathrm{DQPF} = +\Gamma_\mathrm{mass}/\rho_f^0$ bound the adaptive reaction step $\Delta t_\mathrm{rxn} = c_\mathrm{rxn}\Delta\phi_{\max}/\max|\mathrm{DQPF}|$ (`cfl_reaction = 0.5`, `dphi_reaction_max = 0.01`).
    With `reaction.fluid_overpressure_coupling = true` (default), solid continuity receives $\mathrm{DMP} = -\Gamma_\mathrm{mass}/\rho_1^s$ and Darcy continuity receives $\mathrm{DQPF}$ (when `false`, `DMP = (1 - RV)/\Delta t` and Darcy omits `DQPF`, with 4-variable and 6-variable dehydration pore pressures agreeing to `1.0e-8` in `test/test_dehydration_darcy_coupling.jl`), converging outer passes to `reaction.tkerrmax = 1e-3 K`.

**Where this is checked.** `test/test_reaction_pathways.jl`, `test/test_stefan_benchmark.jl`, and [Ice, Hydration & Dehydration](../validation/ice_hydration.md).

---

## Permeability, Consolidation, and Hydrofracturing

### Kozeny-Carman Permeability and Terzaghi Consolidation

Porous rock permeability increases with the cube of porosity under the Kozeny-Carman relation, allowing interconnected pore networks to drain orders of magnitude faster than compacted low-porosity rock ([Carman, 1937](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)):

$$k(\phi) = k_{\phi 0}\left(\frac{\phi}{\phi_0}\right)^3\left(\frac{1 - \phi_0}{1 - \phi}\right)^2$$

Here $k(\phi)$ is rock permeability in $\text{m}^2$, $\phi \in [0, 1)$ is porosity, and $k_{\phi 0}$ is the reference permeability at $\phi_0 = 0.20$.
Coupling this Darcy permeability to elastic pore and grain compressibility reproduces classical Terzaghi pore-pressure diffusion across saturated porous shells ([Terzaghi, 1925](../reference/bibliography.md#Primary-References); [Wang, 2000](../reference/bibliography.md#Primary-References)).

!!! details "Domain bounds and Terzaghi consolidation diffusivity"
    Function `kphi` throws `DomainError` for $\phi < 0$ or $\phi \ge 1$ (`materials.kphim0` $= k_{\phi 0}$).
    With drained compressibility $\beta_d$, Biot-Willis coefficient $K_\mathrm{BW}$, Skempton coefficient $B$, and specific storage $S = \beta_d K_\mathrm{BW}/B$, 1-D pore-pressure relaxation satisfies $\partial_t P_f = c_v\partial_{yy} P_f$ with diffusivity $c_v = k(\phi)/(\eta_f S)$ (matching the analytical Fourier series to 3.5 % pointwise error in `test/test_numerics.jl`).

**Where this is checked.** `test/test_physics.jl`, `test/test_numerics.jl`, and [Spherical Pressure Diffusion](../validation/spherical_pressure_diffusion.md).

### Tensile Hydrofracture Regularization and Surface Venting

What happens when rapid serpentine dehydration or thermal pressurization drives fluid pressure past the confining rock stress plus tensile rock strength?
Once tensile fluid overpressure exceeds the rock tensile strength, tensile hydrofractures open and boost local Darcy permeability up to a fracture ceiling, draining overpressured water rapidly toward outer low-pressure layers and surface vents.
Smooth onset ramping and iterative resistance under-relaxation keep fracture opening numerically stable during nonlinear Picard passes ([Volatile Solubility & Cold Venting](degassing_and_venting.md)).

!!! details "Quadratic onset ramp, fracture permeability ceiling, and relaxation weights"
    With `poroelasticity.hydrofracture = true` (default `false`; basic-node `grids.TEN` from `materials.tenssolidm = 6e7 Pa`, $10^7\;\text{Pa}$ fallback), normalized tensile excess $x = (-(P_t - P_f) - \sigma_t)/\sigma_t$ and `ramp_width` $= \delta \in [0, 1]$ (default `0.0`, tested at $\delta = 0.05$ in `test/test_hydrofracture_stability.jl`) evaluate $s(x;\delta) = 0$ for $x \le 0$, $x^2/(2\delta)$ on $(0,\delta)$, and $x - \delta/2$ for $x \ge \delta$ (`hydrofracture_overpressure_ramp`).
    Effective permeability $k_\phi^\mathrm{eff} = \min(\max(k_\phi[1 + \kappa_\mathrm{frac} s(x;\delta)^\gamma], k_\phi), \max(k_\phi, k_\max))$ uses `kappa_frac = 1e3`, `gamma_frac = 1.0`, and `k_frac_max = 1e-9 m^2` (resistance floor `1e4 Pa s/m^2`), relaxed between plastic passes via $r^{(k)} = \theta r_\mathrm{target}^{(k)} + (1 - \theta)r^{(k-1)}$ (`poroelasticity.theta_frac = 1.0`).

**Where this is checked.** `test/test_hydrofracture_stability.jl`, `test/test_hydrofracture_venting.jl`, and `test/test_dehydration_darcy_coupling.jl`.

---

## Subgrid Hydrothermal Convection

### Porous Rayleigh-Darcy and Open-Water Nusselt Scaling

Kilometer-scale grid cells cannot directly resolve narrow hydrothermal plumes inside fine fractures or high-porosity slurries.
When subgrid hydrothermal convection is enabled, rock thermal conductivity scales up by an effective Nusselt number $Nu$ once local buoyancy exceeds the critical onset threshold ([Horton and Rogers, 1945](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Lapwood, 1948](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Elder, 1967](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Turcotte and Schubert, 2014](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)):

$$Nu_\mathrm{porous} = 1 + c_\mathrm{porous}\left(\frac{Ra_m}{4\pi^2} - 1\right), \qquad Nu_\mathrm{free} = \max\!\left(1,\,c_\mathrm{free}\,Ra^{1/3}\right)$$

Here $Nu$ is the dimensionless ratio of total to conductive heat flux, $Ra_m$ is the porous Rayleigh-Darcy number, $Ra$ is the open-water Rayleigh number, and $c_\mathrm{porous} = 1.0$ and $c_\mathrm{free} = 0.088$ are empirical prefactors.
At low porosities below 30 %, heat transport follows linear porous Rayleigh-Darcy scaling ($Nu_\mathrm{porous}$ above $Ra_m = 4\pi^2 \approx 39.5$).
At high porosities above 70 %, slurries and subsurface oceans follow turbulent $Ra^{1/3}$ boundary-layer scaling ($Nu_\mathrm{free}$ above $Ra = 1100$; [Kraichnan, 1962](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Howard, 1966](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)), with a smooth logarithmic blend connecting the two regimes over intermediate porosities.

### Radial Gravity, Cell-Peclet Damping, and Marker Memory

Five safeguards prevent double counting or numerical oscillation when subgrid hydrothermal conductivity runs alongside the resolved 2-D Darcy flow solver:
1. **Smooth radial gravity** drops linearly to zero at the planetesimal center so Rayleigh numbers vanish smoothly at $r = 0$.
2. **Dynamic aquifer depth** measures the permeable shell thickness above any segregated metallic core.
3. **Near-surface thermal ramping** turns off convective enhancement smoothly as rock temperatures approach the cold surface reference temperature.
4. **Cell-Peclet damping** suppresses the subgrid Nusselt boost wherever the grid already resolves strong Darcy fluid advection directly.
5. **Dedicated marker conductivity memory** under-relaxes hydrothermal conductivity from step to step in its own marker field so high-temperature magma-ocean turbulence never affects the low-temperature hydrothermal state.

!!! details "Rayleigh definitions, smoothstep blend, and `[hydrothermal]` parameters"
    With `hydrothermal.active = true` (default `false`; `rho_fluid_ref = 1000 kg/m^3`, `alpha_fluid = 2e-4 K^-1`, `T_surface_ref = 273.15 K`, `cp_fluid = 4184 J/(kg K)`, `k_fluid_ref = 0.6 W/(m K)`, `mu_fluid_ref = 1e-3 Pa s`, `c_porous = 1.0`, `c_free = 0.088`), $Ra_m = \rho_f^2 c_{p,f} g\alpha_f K\Delta T H/(\mu_f k_\mathrm{cond})$ and $Ra = \rho_f^2 c_{p,f} g\alpha_f\Delta T H^3/(\mu_f k_{f,\mathrm{ref}})$ blend logarithmically via $w_\phi = \xi^2(3 - 2\xi)$ over $\phi \in [0.30, 0.70]$.

    Regularizations use radial gravity $g(r) = g_\mathrm{surf}(r/R_\mathrm{planet})$ inside the body (`dynamic_gravity = true`, fallback `gravity = 0.5 m/s^2`), aquifer thickness $H_\mathrm{eff} = \mathrm{clamp}(R_\mathrm{planet} - r_\mathrm{core}, 100, 10000)\;\text{m}$ (`dynamic_layer_depth = true`), quadratic ramp $w_{T,\mathrm{hyd}} = \mathrm{clamp}(\Delta T/5.0, 0, 1)^2$ (`dT_min = 5.0 K`, conductivity bounds `[1e-3, 1e6] W/(m K)`), cell-Peclet weight $w_\mathrm{res} = \mathrm{clamp}(Pe_\mathrm{cell}/2.0, 0, 1)$ from $Pe_\mathrm{cell} = |\mathbf{q}_D|\min(\Delta x, \Delta y)\rho_f c_{p,f}/k_\mathrm{cond}$ (`Pe_crit = 2.0`), and Picard memory `k_hydro_m` (`picard_damping = 0.5`, reset to $0$ whenever subfreezing, inside the core, or in sticky air).

**Where this is checked.** `test/test_hydrothermal_convection.jl` and [Hydrothermal Convection & Spherical Cell Flow](../validation/hydrothermal_flow.md).
