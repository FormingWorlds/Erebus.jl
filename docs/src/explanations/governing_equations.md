# Governing Equations

Which partial differential equations and constitutive laws does `Erebus.jl` solve, and what does each term represent physically?
A planetesimal consists of porous silicate rock and metallic iron hosting pore ice, liquid water, or melt.
The code balances four coupled fields: mechanical force on the rock matrix, Darcy flow of pore fluid, thermal energy, and self-gravity.

Spatial stencils and Marker-in-Cell projections appear in [Discretization & Numerics](discretization_numerics.md), and sparse direct and Krylov linear solvers appear in [Linear System Solvers](linear_solvers.md).
Hydrothermal closures appear in [Ice, Hydration & Hydrothermal Flow](hydration_and_hydrothermal.md), while melting, two-phase compaction, and core segregation appear in [Silicate Melting & Soft Turbulence](rock_melting.md), [Magma Ascent & Matrix Compaction](magma_compaction.md), and [Iron Core Formation & Metal Segregation](core_formation.md).

---

## Hydromechanical Conservation Equations

### Solid Momentum and Mass Continuity

How do gravity and pore pressure deform a fluid-saturated porous planetesimal?
The short answer: rock creeps slowly so inertia is negligible (Reynolds number $\mathrm{Re} \ll 1$), and total pressure gradients plus deviatoric matrix stresses balance self-gravity.
Solid velocity divergence follows viscous pore compaction, poroelastic compression, and mineral reaction volume change ([Gerya, 2019](../reference/bibliography.md#Primary-References)).

Let $\sigma'_{ij}$ in $\text{Pa}$ be the solid deviatoric stress tensor, $P_t$ in $\text{Pa}$ the total mixture pressure, $\phi$ the dimensionless rock pore fraction, $\rho_s$ and $\rho_f$ in $\text{kg/m}^3$ the solid grain and pore-fluid densities, and $g_i$ in $\text{m/s}^2$ the gravitational acceleration vector.
With bulk mixture density $\rho_\mathrm{total} = (1 - \phi)\rho_s + \phi\rho_f$, mixture momentum balance satisfies:

$$\frac{\partial \sigma'_{ij}}{\partial x_j} - \frac{\partial P_t}{\partial x_i} + \rho_\mathrm{total} g_i = 0$$

Kinematically, solid mass continuity relates solid velocity $\mathbf{v}_s$ in $\text{m/s}$ to the Lagrangian material derivative $\mathrm{D}/\mathrm{D}t$ via $\nabla \cdot \mathbf{v}_s = -\mathrm{D}\ln(1 - \phi)/\mathrm{D}t$ in the absence of reactions.
In the discrete Stokes-Darcy matrix (`assemble_hydromechanical_lse!`), the solid continuity row expands compaction and poroelastic storage over step $\Delta t$ in $\text{s}$ with bulk compaction viscosity $\eta_\phi = \texttt{solver.etaphikoef}\cdot\eta/\phi$ in $\text{Pa}\cdot\text{s}$:

$$\nabla \cdot \mathbf{v}_s = -\frac{P_t - P_f}{\eta_\phi(1 - \phi)} - \beta_d\left(\frac{\Delta P_t}{\Delta t} - K_\mathrm{BW}\frac{\Delta P_f}{\Delta t}\right) + \mathrm{DMP}$$

Here $P_f$ in $\text{Pa}$ is pore-fluid pressure, $\Delta P_t$ and $\Delta P_f$ are step pressure increments, $\beta_d$ in $\text{Pa}^{-1}$ is drained compressibility, and $K_\mathrm{BW}$ is the Biot-Willis coefficient.
The reaction solid volume-source rate $\mathrm{DMP}$ in $\text{s}^{-1}$ enters unconditionally: $\mathrm{DMP} = -\Gamma_\mathrm{mass}/\rho_1^s$ when `reaction.fluid_overpressure_coupling = true` and $\mathrm{DMP} = (1 - RV)/\Delta t$ when `false`, where $\Gamma_\mathrm{mass}$ in $\text{kg/(m}^3\cdot\text{s)}$ is solid mass loss rate, $\rho_1^s$ in $\text{kg/m}^3$ is reacted solid grain density, and $RV$ is reacted-to-initial bulk density ratio ([Ice, Hydration & Hydrothermal Flow](hydration_and_hydrothermal.md#Kinetic-Relaxation-Modes-and-Coupled-Enthalpy-Volume-Rates)).

**Where this is checked.** [Spherical Compaction](../validation/spherical_compaction.md) and [Spherical Momentum](../validation/spherical_momentum.md) test the solid continuity and momentum operators against 1-D spherical and analytical solutions.

### Darcy Pore-Fluid Flux and Fluid Continuity

How does liquid water percolate through the deforming rock matrix?
The short answer: pore fluid filters relative to the solid matrix under Darcy's law, driven by pore-pressure gradients and thermal buoyancy, while fluid continuity balances Darcy divergence against viscous pore closure, poroelastic storage, and dehydration water release.

Let $\mathbf{q}_D = \phi(\mathbf{v}_f - \mathbf{v}_s)$ in $\text{m/s}$ be the Darcy discharge flux, $k_\phi$ in $\text{m}^2$ the matrix permeability (`kphi`), and $\eta_f(T)$ in $\text{Pa}\cdot\text{s}$ the dynamic fluid viscosity (`compute_fluid_viscosity`).
Percolation relative to the solid matrix follows Darcy's law:

$$\mathbf{q}_D = -\frac{k_\phi}{\eta_f(T)}\left(\nabla P_f - \rho_f(T)\mathbf{g}\right)$$

Above the melting temperature $T_\mathrm{melt} = 273.0\;\text{K}$ (`thermodynamics.tmfluidphase`), liquid-water thermal expansion $\alpha_f$ in $\text{K}^{-1}$ lowers fluid density from $\rho_{f0} = 1000\;\text{kg/m}^3$ (`materials.rhofluidm`):

$$\rho_f(T) = \rho_{f0}\max\!\left(0.1,\; 1.0 - \alpha_f(T - T_\mathrm{melt})\right)$$

The baseline `materials.alphafluidm` is $5\times 10^{-5}\;\text{K}^{-1}$ (set $2\times 10^{-4}$ to $5\times 10^{-4}\;\text{K}^{-1}$ for hydrothermal water plumes).
Arrhenius fluid viscosity bounds and tensile hydrofracture permeability enhancement $k_\phi^\mathrm{eff}$ appear in [Ice, Hydration & Hydrothermal Flow](hydration_and_hydrothermal.md).

Kinematically, non-reactive compressible fluid continuity with incompressible grains satisfies $\nabla \cdot \mathbf{q}_D = \mathrm{D}\ln(1 - \phi)/\mathrm{D}t - \phi\beta_f\,\mathrm{D}P_f/\mathrm{D}t$ with fluid compressibility $\beta_f$ in $\text{Pa}^{-1}$.
The assembled Stokes-Darcy fluid continuity row uses the Skempton coefficient $B$ and reaction fluid source $\mathrm{DQPF}$ in $\text{s}^{-1}$:

$$\nabla \cdot \mathbf{q}_D = \frac{P_t - P_f}{\eta_\phi(1 - \phi)} + \beta_d K_\mathrm{BW}\left(\frac{\Delta P_t}{\Delta t} - \frac{\Delta P_f}{B\,\Delta t}\right) + \mathrm{DQPF}$$

Here $\mathrm{DQPF} = +\Gamma_\mathrm{mass}/\rho_f^0$ with reference water density $\rho_f^0 = 1000\;\text{kg/m}^3$ (`src/constants.jl`).
When `reaction.fluid_overpressure_coupling = true` (default), $\mathrm{DQPF}$ enters the Darcy continuity row above (giving two-phase volume change $\mathrm{DMP} + \mathrm{DQPF} = \Gamma_\mathrm{mass}(1/\rho_f^0 - 1/\rho_1^s)$).
When `reaction.fluid_overpressure_coupling = false`, the Darcy continuity row omits $\mathrm{DQPF}$, while the `DQPF` grid still feeds the reaction $\Delta t$ limiter and Stokes-skip condition 5.

**Where this is checked.** [Spherical Darcy Flow](../validation/spherical_darcy_flow.md) and `test/test_dehydration_darcy_coupling.jl` verify Darcy flux and reaction-driven overpressure.

---

## Poroelasticity, Effective Stress, and Viscoelasticity

### Linear Poroelastic Coefficients

How do solid-grain and pore-fluid compressibilities couple mechanical confining pressure to pore pressure?
The short answer: linear Biot poroelasticity maps grain compressibility $\beta_s$, fluid compressibility $\beta_f$, and elastic shear modulus $G$ into three bounded coefficients ($\beta_d, K_\mathrm{BW}, B$) evaluated on porosity clamped to $[\phi_\min, \phi_\max]$ ([Wang, 2000](../reference/bibliography.md#Primary-References)).

With elastic pore compliance $\beta_\phi = \phi / G$ in $\text{Pa}^{-1}$ (`materials.gggsolidm`), drained skeletal compressibility $\beta_d$ in $\text{Pa}^{-1}$ under constant pore pressure is:

$$\beta_d = \frac{\beta_\phi + \beta_s}{1 - \phi}$$

The dimensionless Biot-Willis coefficient $K_\mathrm{BW} \in [0, 1]$ weights pore-pressure support in total continuity:

$$K_\mathrm{BW} = 1 - \frac{\beta_s}{\beta_d}$$

In the incompressible-grain limit ($\beta_s \to 0$), $K_\mathrm{BW} \to 1$; as $\phi \to 0$ ($\beta_d \to \beta_s$), $K_\mathrm{BW} \to 0$.
The dimensionless Skempton coefficient $B \in [0, 1]$ gives the undrained pore-pressure rise per unit confining-pressure rise:

$$B = \frac{\beta_d - \beta_s}{\beta_d - \beta_s + \phi(\beta_f - \beta_s)}$$

When $\beta_f \to 0$ and $\beta_s \to 0$, $B$ reaches its clamped upper bound $1$.
Clamping $\phi$ to $[\texttt{poroelasticity.phimin}, \texttt{poroelasticity.phimax}]$ (`[1e-4, 0.9999]`) prevents singular division near $\phi = 0$ or $\phi = 1$.

**Where this is checked.** [Spherical Pressure Diffusion](../validation/spherical_pressure_diffusion.md) and `test/test_physics.jl` test poroelastic storage and asymptotic limits.

### Terzaghi Effective Stress, Plastic Yield, and Maxwell Viscoelasticity

When does porous rock deform elastically, creep viscously, shear plastically, or crack under fluid overpressure?
The short answer: Terzaghi effective pressure $P_\mathrm{eff} = P_t - P_f$ controls both Mohr-Coulomb shear yielding and tensile hydrofracture, while a discrete Maxwell constitutive law combines elastic shear memory with viscous and plastic flow ([Terzaghi, 1925](../reference/bibliography.md#Primary-References); [Gerya, 2019](../reference/bibliography.md#Primary-References)).

With solid-skeleton pressure $P_s$ satisfying $P_t = (1 - \phi)P_s + \phi P_f$, Terzaghi effective pressure is $P_\mathrm{eff} = P_t - P_f = (1 - \phi)(P_s - P_f)$, and the effective stress tensor is $\sigma'^{\mathrm{eff}}_{ij} = \sigma'_{ij} - P_\mathrm{eff}\delta_{ij}$.
Shear failure follows the Drucker-Prager / Mohr-Coulomb yield envelope for second stress invariant $\sigma_\mathrm{II}$ in $\text{Pa}$:

$$\sigma_\mathrm{yield} = C + \mu P_\mathrm{eff}$$

Here $C$ in $\text{Pa}$ is rock cohesion (`materials.cohessolidm`) and $\mu$ is the internal friction coefficient (`materials.frictsolidm`).
When fluid overpressure drives $P_\mathrm{eff} < -\sigma_t$, where $\sigma_t$ in $\text{Pa}$ is rock tensile strength (`materials.tenssolidm`, default $6\times 10^7\;\text{Pa}$), tensile failure opens fractures (`poroelasticity.hydrofracture`).

Deviatoric strain rate $\dot{\varepsilon}'_{ij}$ in $\text{s}^{-1}$ sums viscous creep at viscosity $\eta$ in $\text{Pa}\cdot\text{s}$ and elastic shear rate with modulus $G$ in $\text{Pa}$ and rotation-invariant Jaumann objective stress derivative $\mathcal{D}\sigma'_{ij}/\mathcal{D}t$ ([Gerya, 2019](../reference/bibliography.md#Primary-References)):

$$\dot{\varepsilon}'_{ij} = \frac{\sigma'_{ij}}{2\eta} + \frac{1}{2G}\frac{\mathcal{D}\sigma'_{ij}}{\mathcal{D}t}$$

Backward-Euler integration over $\Delta t$ updates deviatoric stress from step-start $\sigma'^{(0)}_{ij}$ as:

$$\sigma'_{ij} = 2\eta_\mathrm{eff}\dot{\varepsilon}'_{ij} + Z_\mathrm{visc}\sigma'^{(0)}_{ij}, \qquad \eta_\mathrm{eff} = \frac{\eta G \Delta t}{\eta + G\Delta t}, \qquad Z_\mathrm{visc} = \frac{\eta}{\eta + G\Delta t}$$

**Where this is checked.** `test/test_numerics.jl` and `test/test_hydrofracture_stability.jl` verify Maxwell relaxation, plastic yielding, and tensile failure.

---

## Thermal Energy Conservation

How does `Erebus.jl` evolve temperature across conduction, fluid flow, decay heating, and phase transitions?
The short answer: an implicit finite-difference heat solver balances conductive flux divergence against upwind Darcy heat advection, short-lived radionuclide decay, mechanical dissipation, and phase-change enthalpy terms.

With bulk specific heat capacity $c_p$ in $\text{J/(kg}\cdot\text{K)}$ (including silicate apparent latent heat capacity) and thermal conductivity $k$ in $\text{W/(m}\cdot\text{K)}$, energy conservation reads:

$$\rho_\mathrm{total} c_p \frac{\partial T}{\partial t} = \nabla \cdot (k\nabla T) + Q_\mathrm{fluid} + Q_\mathrm{radiogenic} + Q_\mathrm{adiabatic} + Q_\mathrm{shear} + Q_\mathrm{ice} + \mathrm{DHP} + Q_\mathrm{seg} + Q_\mathrm{lat}$$

Each volumetric source on the right-hand side carries units of $\text{W/m}^3$:
- Pore-fluid advection $Q_\mathrm{fluid}$ evaluates first-order upwind $-(\rho c_p)_f\,\mathbf{q}_D \cdot \nabla T$ in the solid frame, weighted on inflow faces by $m_F = w_F/w_P$ when `geometry.spherical_flow = true` ([Spherical Face Weights in the Continuity Rows](discretization_numerics.md#Spherical-Face-Weights-in-the-Continuity-Rows)).
- Mechanical terms $Q_\mathrm{adiabatic}$ and $Q_\mathrm{shear}$ supply adiabatic pressure-work heating and viscous, compaction, plus Darcy friction dissipation.
- Phase terms $Q_\mathrm{ice}$ and $\mathrm{DHP}$ supply $273\;\text{K}$ pore-ice fusion enthalpy and mineral hydration/dehydration reaction enthalpy.
- Segregation term $Q_\mathrm{seg}$ sums metal/melt gravitational dissipation and counterflow sensible heat.
- Shared accumulator $Q_\mathrm{lat}$ sums surface-venting sublimation cooling ($-L_\mathrm{sublimation}\rho_f S_\mathrm{vent}$) and subliquidus silicate melt crystallization heat ([Magma Ascent & Matrix Compaction](magma_compaction.md)).

**Where this is checked.** [Spherical Heat Conduction](../validation/thermal_conduction.md) and [Hydrothermal Convection & Spherical Cell Flow](../validation/hydrothermal_flow.md) test conductive, radiogenic, and advective heat balance.

### Radiogenic Decay Kinetics

How are $^{26}\mathrm{Al}$ and $^{60}\mathrm{Fe}$ decay powers distributed between silicate rock and metallic iron?
The short answer: specific powers referenced to bulk CI chondrite (iron mass fraction $X_\mathrm{CI} = 0.182$) place all $^{26}\mathrm{Al}$ in silicate and split $^{60}\mathrm{Fe}$ between metal and oxidized silicate iron, integrated analytically over each time step.

With host-element abundance $f_i$ in $\text{kg}^{-1}$, initial isotopic ratio $r_{i,0}$, decay energy $E_i$ in $\text{J}$, and mean lifetime $\tau_i = t_{1/2,i}/\ln 2$ in $\text{s}$, bulk CI specific power $Q_i(t)$ in $\text{W/kg}$ at time $t$ after Calcium-Aluminium-rich Inclusions (CAIs) is:

$$Q_i(t) = f_i \, r_{i,0} \, \frac{E_i}{\tau_i}\exp\!\left(-\frac{t}{\tau_i}\right), \qquad i \in \{\mathrm{al}, \mathrm{fe}\}$$

Let $w_m$ be the body metal mass fraction (converted from `coreformation.Xfe_bulk` when `:metal` markers exist, else $X_\mathrm{CI}$) and $X_m = \min(w_m, X_\mathrm{CI})$.
Phase specific powers in $\text{W/kg}$ are:

$$Q_\mathrm{al,silicate}(t) = \frac{Q_\mathrm{al}(t)}{1 - X_m}, \qquad Q_\mathrm{fe,metal}(t) = \frac{Q_\mathrm{fe}(t)}{X_\mathrm{CI}}, \qquad Q_\mathrm{fe,silicate}(t) = \frac{Q_\mathrm{fe}(t)}{X_\mathrm{CI}}\frac{X_\mathrm{CI} - X_m}{1 - X_m}$$

When $w_m \le X_\mathrm{CI}$, bulk rock power equals $Q_\mathrm{al} + Q_\mathrm{fe}$ and remaining iron resides in silicate; when $w_m > X_\mathrm{CI}$, silicate carries zero $^{60}\mathrm{Fe}$ and total $^{60}\mathrm{Fe}$ scales with excess metal.
Over $[t_n, t_n + \Delta t]$, each rate is step-averaged exactly (using a 4-term Taylor series for $\Delta t/\tau_i < 10^{-8}$):

$$\overline{Q}_i(t_n, \Delta t) = Q_i(t_n)\,\frac{1 - \exp(-\Delta t/\tau_i)}{\Delta t/\tau_i}$$

**Where this is checked.** [Spherical Heat Conduction](../validation/thermal_conduction.md) and `test/test_physics.jl` test exponential decay and step averaging.

### Radiogenic Power Under Silicate Hydration

Why does `Erebus.jl` scale marker radiogenic heating by an anhydrous volume factor during serpentinization?
The short answer: binding pore water into serpentine swells solid grain volume without adding $^{26}\mathrm{Al}$ or $^{60}\mathrm{Fe}$ atoms or renormalizing `Xfe_bulk`.
Multiplying solid grain power by the anhydrous volume share keeps the decay power of each Lagrangian rock parcel invariant ([Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

In `radiogenic_heating!`, a rock marker with porosity $\phi$ (or dry porosity $\phi_d$ under `porosity.model = :henke2012`), metal volume fraction $\phi_\mathrm{fe}$ (`Xfe_bulk[m]`), wet silicate molar fraction $X_W^s$, silicate density $\rho_s$ (`materials.rhosolidm`, default $3300\;\text{kg/m}^3$), metal density $\rho_\mathrm{metal}$ (`coreformation.rho_metal`), and pore-fluid heating $H_{r,\mathrm{fluid}}$ (`0` by default) evaluates:

$$Q_\mathrm{radiogenic} = (1 - \phi)\,f_{D,\mathrm{vol}}(X_W^s)\left[(1 - \phi_\mathrm{fe})\rho_s\left(\overline{Q}_\mathrm{al,silicate} + \overline{Q}_\mathrm{fe,silicate}\right) + \phi_\mathrm{fe}\rho_\mathrm{metal}\overline{Q}_\mathrm{fe,metal}\right] + \phi H_{r,\mathrm{fluid}}$$

When `reaction.active = true` and `porosity.model` is not `:henke2012`, `anhydrous_silicate_volume_fraction` evaluates $f_{D,\mathrm{vol}}(X_W^s) = V_D^s / ((1 - X_W^s)V_D^s + X_W^s V_W^s)$ from dry ($V_D^s$) and serpentine ($V_W^s$) molar volumes ($f_{D,\mathrm{vol}} \approx 0.81$ at $X_W^s = 0.5$ and $0.685$ at $X_W^s = 1$, preventing a $1.46\times$ heating inflation).
When `reaction.active = false` or `porosity.model = :henke2012`, $f_{D,\mathrm{vol}} = 1$ (and under `:henke2012`, $\phi$ is replaced by $\phi_d$ with zero pore-fluid term; standalone `compute_marker_properties!(...; compute_hr=true)` scales only the silicate term by $1 - \phi$, whereas `simulation_loop` uses `radiogenic_heating!`).
Three body-level limits apply:
- Phase concentrations come from `coreformation.Xfe_bulk`, so accreted shells with differing `accretion.Xfe_bulk_accreted` do not re-normalize the CI budget.
- Metal mass conversion uses `materials.rhosolidm[1]`.
- Redox iron exchange alters `Xfe_bulk[m]` without re-scaling $^{60}\mathrm{Fe}$ concentrations.

**Where this is checked.** `test/test_reaction_pathways.jl` and [Ice, Hydration & Dehydration](../validation/ice_hydration.md) verify parcel power invariance across hydration.

### Pore-Ice Fusion and Mineral Reaction Enthalpy

How do $273\;\text{K}$ ice melting and serpentine reactions exchange latent heat with the temperature field?
The short answer: pore-ice melting absorbs conservative enthalpy increments across a narrow $2\;\text{K}$ temperature ramp, while reversible olivine hydration and serpentine dehydration release or consume reaction enthalpy proportional to the water-rock mass transfer rate.

Across $[T_\mathrm{melt}, T_\mathrm{melt} + \Delta T_\mathrm{ice}]$ (`tmfluidphase = 273.0 K`, `dT_ice = 2.0 K`), liquid pore-water fraction is $f_\mathrm{liq}(T) = \mathrm{clamp}((T - T_\mathrm{melt})/\Delta T_\mathrm{ice}, 0, 1)$.
When `thermodynamics.ice_latent_heat = true` (inactive under `porosity.model = :henke2012`), each pressure node with rock porosity $\phi_\mathrm{rock}^n$, ice density $\rho_\mathrm{ice}$ (`thermodynamics.rho_ice`, default $1000\;\text{kg/m}^3$), and latent heat $L_f = 3.3355\times 10^5\;\text{J/kg}$ (`thermodynamics.Lᶠ`) applies:

$$Q_\mathrm{ice} = -\phi_\mathrm{rock}^n \rho_\mathrm{ice} L_f \frac{f_\mathrm{liq}(T^{n+1}) - f_\mathrm{liq}(T^n)}{\Delta t}$$

Reversible serpentinization ($\mathrm{W_{sil}} \rightleftharpoons \mathrm{D_{sil}} + \mathrm{H_2O}$) transfers solid mass at rate $\Gamma_\mathrm{mass}$ in $\text{kg/(m}^3\cdot\text{s)}$ with molar enthalpy $\Delta h_\mathrm{rxn}$ (`reaction.delta_H`, default $40\;\text{kJ/mol}$) and water molar mass $M_{\mathrm{H_2O}} = 0.018015\;\text{kg/mol}$:

$$\mathrm{DHP} = -\Gamma_\mathrm{mass}\frac{\Delta h_\mathrm{rxn}}{M_{\mathrm{H_2O}}}$$

During outer thermochemical passes, non-negative linearized slopes $(C_\mathrm{ice} + C_\mathrm{rxn})(T^{(k+1)} - T^{(k)})/\Delta t$ stabilize the implicit solve until temperature and enthalpy residuals drop below `reaction.tkerrmax` ($10^{-3}\;\text{K}$).
Full Clapeyron equilibrium curves, `:univariant` versus `:solid_solution` thermodynamics, kinetic modes, and subgrid Rayleigh-Darcy Nusselt conductivity $k_\mathrm{eff}$ are derived in [Ice, Hydration & Hydrothermal Flow](hydration_and_hydrothermal.md).

**Where this is checked.** `test/test_energy_balance.jl` and [Ice, Hydration & Dehydration](../validation/ice_hydration.md) test the $273\;\text{K}$ and $773\;\text{K}$ enthalpy plateaus (using calibrated `delta_H`/`delta_S` for the $773\;\text{K}$ benchmark).

### Spherical Conduction Metric and Surface Radiation

How does a 2-D Cartesian heat stencil reproduce 3-D spherical radial cooling and radiative heat loss to space?
The short answer: adding the geometric radial curvature source $Q_\mathrm{metric}$ converts the 2-D Laplacian into the 3-D spherical radial heat operator, while a linearized Stefan-Boltzmann harmonic face conductivity couples rock cells implicitly to disk gas.

In radial symmetry about $(x_c, y_c)$, 3-D spherical heat-flux divergence $\partial_r q_r + (2/r)q_r$ exceeds 2-D Cartesian divergence $\partial_r q_r + (1/r)q_r$ by $(1/r)q_r = -(k/r)\partial_r T$.
With `geometry.spherical_metric = true`, `Erebus.jl` adds the regularized curvature source at $r_\mathrm{eff} = \sqrt{(x - x_c)^2 + (y - y_c)^2 + \epsilon_r^2}$, where $\epsilon_r = \texttt{geometry.metric\_regularization\_cells}\cdot\min(\Delta x, \Delta y)$ (default $0.5$ cells):

$$Q_\mathrm{metric} = \frac{k}{r_\mathrm{eff}^2}\left[(x - x_c)\frac{\partial T}{\partial x} + (y - y_c)\frac{\partial T}{\partial y}\right]$$

At the planetesimal surface, radiative cooling flux $F_\mathrm{rad} = \epsilon\sigma_\mathrm{SB}(T_\mathrm{surf}^4 - T_\mathrm{disk}^4)$ in $\text{W/m}^2$ with emissivity $\epsilon$ and Stefan-Boltzmann constant $\sigma_\mathrm{SB} = 5.670374419\times 10^{-8}\;\text{W/(m}^2\cdot\text{K}^4)$ (`thermodynamics.sigma_sb`) factors into $F_\mathrm{rad} = h_\mathrm{rad}(T_\mathrm{surf} - T_\mathrm{disk})$ with $h_\mathrm{rad} = \epsilon\sigma_\mathrm{SB}(T_\mathrm{surf}^2 + T_\mathrm{disk}^2)(T_\mathrm{surf} + T_\mathrm{disk})$ in $\text{W/(m}^2\cdot\text{K)}$.
Combining half-cell rock conduction across spacing $\Delta$ in series with surface radiation yields a positive, unconditionally stable (A-stable) harmonic boundary face conductivity:

$$k_\mathrm{interface}^\mathrm{eff} = \frac{2 k_\mathrm{rock} h_\mathrm{rad} \Delta}{2 k_\mathrm{rock} + h_\mathrm{rad} \Delta}$$

**Where this is checked.** [Spherical Heat Conduction](../validation/thermal_conduction.md) and `test/test_geometry_radiation.jl` verify spherical cooling and radiative equilibrium.

---

## Drift-Flux Segregation and Self-Gravity

### Core and Silicate Melt Drift-Flux Equations

How do dense liquid metal and buoyant silicate melt migrate without destabilizing the Stokes-Darcy matrix?
The short answer: operator-split finite-volume drift-flux transport moves molten metal and silicate melt relative to the deforming matrix, depositing gravitational potential energy and pairwise donor-receiver sensible heat into the thermal solve.

For molten metal volume fraction $\phi_m$ moving at bulk matrix velocity $\mathbf{v}_\mathrm{matrix}$ and relative segregation velocity $\mathbf{v}_\mathrm{seg}$ in $\text{m/s}$, volume conservation reads:

$$\frac{\partial \phi_m}{\partial t} + \nabla \cdot (\phi_m \mathbf{v}_\mathrm{matrix}) + \nabla \cdot (\phi_m \mathbf{v}_\mathrm{seg}) = 0$$

Relative drift speed blends porous Darcy percolation in solid rock with hindered Stokes settling above silicate disaggregation via a $C^1$ cubic Hermite weight ([Iron Core Formation & Metal Segregation](core_formation.md); buoyant silicate melt drift appears in [Magma Ascent & Matrix Compaction](magma_compaction.md)).
Realized metal or melt volume flux $J$ in $\text{m/s}$ across density contrast $\Delta\rho$ in $\text{kg/m}^3$ under local gravity $g$ releases viscous gravitational dissipation:

$$Q_\mathrm{diss} = \Delta\rho \, g \, J$$

When migrating melt of mass $m_\mathrm{melt,in}$ and heat capacity $c_{p,\mathrm{melt}}$ crosses from a donor cell at $T_\mathrm{donor}$ into a receiver cell at $T_\mathrm{rec}$, pairwise enthalpy exchange $\Delta H_\mathrm{rec} = m_\mathrm{melt,in} c_{p,\mathrm{melt}}(T_\mathrm{donor} - T_\mathrm{rec})$ conserves total sensible heat while keeping donor temperature unchanged.

**Where this is checked.** [Core Formation](../validation/core_formation.md) and `test/test_magma_transport.jl` test drift-flux mass and energy conservation.

### Two-Dimensional Poisson Self-Gravity

When is the 2-D Cartesian Poisson gravity solver exact, and why does it overpredict gravity above a dense core?
The short answer: scaling density by $2/3$ in the 2-D Poisson equation matches the interior radial gravity of a uniform 3-D sphere, whereas cylindrical $1/r$ decay outside a dense central core overpredicts differentiated surface gravity ([Gerya, 2019](../reference/bibliography.md#Primary-References)).

When `geometry.gravity_mode = :poisson2d` (intended for 2-D planar disks with `geometry.spherical_metric = false`), `solve_gravity!` solves for gravitational potential $\Phi$ in $\text{m}^2/\text{s}^2$ with Newtonian constant $G$:

$$\nabla^2 \Phi = 4\pi G \left(\frac{2}{3}\rho\right), \qquad g_x = -\frac{\partial \Phi}{\partial x}, \qquad g_y = -\frac{\partial \Phi}{\partial y}$$

For uniform density $\rho$, radial integration gives $g(r) = \frac{4}{3}\pi G\rho r$ for $r \le R$, matching a 3-D sphere.
Outside a dense core of radius $r_c$ and density $\rho_c$ inside a mantle of radius $R$ and density $\rho_m$, the 2-D cylindrical Green's function decays as $1/r$ instead of $1/r^2$:

$$\frac{g_\mathrm{poisson2d}(R)}{g_\mathrm{3D}(R)} \approx \frac{\rho_m R + (\rho_c - \rho_m)r_c^2/R}{\rho_m R + (\rho_c - \rho_m)r_c^3/R^2}$$

The core-excess gravity term scales $R/r_c$ times larger than in 3-D; for $r_c = 0.5R$, $\rho_c = 7000\;\text{kg/m}^3$, and $\rho_m = 3000\;\text{kg/m}^3$, `:poisson2d` overpredicts core-excess surface gravity by $2.0\times$ and total surface gravity by $14.3\%$.

**Where this is checked.** `test/test_gravity_differentiated.jl` compares `:poisson2d` and `:enclosed_mass` against analytical two-layer spheres.

### Three-Dimensional Enclosed-Mass Self-Gravity

How does the default `:enclosed_mass` solver compute 3-D spherical gravity without spurious grid circulation or rigid body drift?
The short answer: it integrates 3-D spherical shell mass from markers into radial bins, integrates potential $\Phi(r)$ inward so discrete staggered gradients have zero curl, and subtracts any net 2-D body-force acceleration caused by non-radial mass asymmetries.

By default (`geometry.gravity_mode = :enclosed_mass`), rock markers (`tm < 3`) with area $A_m$ and spherical weight $2r_m$ accumulate into $N_r = \texttt{geometry.gravity\_nr\_factor} \times N_x$ radial bins up to radius $R$:

$$M_\mathrm{3D}(<r) = \sum_{r_m < r,\;\mathrm{tm}_m < 3} \rho_m A_m (2r_m), \qquad g(r) = \begin{cases} g(r_1)\,r/r_1, & r < r_1 \\ G M_\mathrm{3D}(<r)/r^2, & r_1 \le r \le R \\ G M_\mathrm{total}/r^2, & r > R \end{cases}$$

Here $r_1 = R/N_r$ regularizes $g(0) = 0$.
Potential $\Phi(r) = -G M_\mathrm{total}/r_\max - \int_r^{r_\max} g(r')\,\mathrm{d}r'$ is evaluated on pressure nodes so staggered gradients $g_{x,(i,j)} = -(\Phi_{i,j+1} - \Phi_{i,j})/\Delta x$ and $g_{y,(i,j)} = -(\Phi_{i+1,j} - \Phi_{i,j})/\Delta y$ have exact zero discrete curl, preventing false circulation in hydrostatically stratified spheres.

When density is laterally asymmetric, `remove_net_body_acceleration!` subtracts uniform accelerations $a_x = (\sum_{V_x}\rho_x g_x)/(\sum_{V_x}\rho_x)$ and $a_y = (\sum_{V_y}\rho_y g_y)/(\sum_{V_y}\rho_y)$ (adding $a_x(x - x_c) + a_y(y - y_c)$ to $\Phi$) so net 2-D momentum force vanishes and the planetesimal does not drift rigidly.

!!! details "Body-frame potential and self-gravity caveats"
    - For a uniform sphere, central potential reaches $\Phi(0) \approx -1.5 G M_\mathrm{total}/R$; directly interpolating radial $g(r)(x - x_c)/r$ onto faces instead of differentiating $\Phi$ would leave a discrete curl of a few percent of $g/\Delta x$.
    - Subtracting $(a_x, a_y)$ sets $\Phi$ in the accelerating frame of the body, zeroes the unweighted 2-D body-force sum (while the $2r$-weighted 3-D shell force sum can remain non-zero), and is not applied under `:poisson2d`.

![Two-layer differentiated body self-gravity benchmark](../assets/gravity_two_layer_benchmark.png)

*Figure 1: Radial acceleration $g(r)$ (panel a) and core-excess gravity anomaly $g_\mathrm{excess}(r) = g(r) - \frac{4}{3}\pi G\rho_m r$ (panel b, showing 3-D $1/r^2$ versus 2-D $1/r$ exterior decay) for a differentiated body ($R = 50\;\text{km}$, $r_c = 25\;\text{km}$, $\rho_c = 7000\;\text{kg/m}^3$, $\rho_m = 3000\;\text{kg/m}^3$).*

**Where this is checked.** `test/test_gravity_differentiated.jl`, [Core Formation](../validation/core_formation.md), and [3-D Spherical Geometry & Porous Melting Regimes](../validation/sphere_l16_3d.md).
