# Governing Equations

This section states the complete mathematical system of partial differential equations and constitutive relations solved in `Erebus.jl`.

---

## Hydromechanical Conservation Equations

The mechanical response of a two-phase deformable porous medium saturated with fluid is governed by the coupled Stokes-Darcy equations ([Gerya, 2019](../reference/bibliography.md#Primary-References)).

### 1. Solid Momentum Conservation
In the creeping-flow limit (negligible inertia, $\text{Re} \ll 1$), momentum conservation for the combined solid-fluid mixture is:

$$\frac{\partial \sigma_{ij}'}{\partial x_j} - \frac{\partial P_t}{\partial x_i} + \rho_{\text{total}} g_i = 0$$

| Symbol | Description | Units |
|:---|:---|:---|
| $\sigma_{ij}'$ | Deviatoric stress tensor of the solid matrix | $\text{Pa}$ |
| $P_t$ | Total mechanical mixture pressure | $\text{Pa}$ |
| $\rho_{\text{total}}$ | Bulk mixture density: $(1 - \phi)\rho_s + \phi\rho_f$ | $\text{kg/m}^3$ |
| $g_i$ | Gravitational acceleration vector | $\text{m/s}^2$ |

### 2. Solid Mass Continuity
Conservation of solid mass accounting for volumetric compaction is:

$$\nabla \cdot \mathbf{v}_s = - \frac{D \ln(1 - \phi)}{Dt}$$

where $\mathbf{v}_s$ is solid matrix velocity [$\text{m/s}$], $\phi$ is porosity [-], and $D/Dt$ is the material derivative.

### 3. Darcy Pore Fluid Flux and Thermal Buoyancy
Percolation of pore fluid relative to the solid matrix follows Darcy's law:

$$\mathbf{q}_D = - \frac{k_\phi}{\eta_f} \left(\nabla P_f - \rho_f(T) \mathbf{g}\right)$$

| Symbol | Description | Units |
|:---|:---|:---|
| $\mathbf{q}_D$ | Darcy fluid discharge flux: $\phi (\mathbf{v}_f - \mathbf{v}_s)$ | $\text{m/s}$ |
| $k_\phi$ | Porosity-dependent permeability | $\text{m}^2$ |
| $\eta_f$ | Dynamic fluid viscosity | $\text{Pa}\cdot\text{s}$ |
| $P_f$ | Pore fluid pressure | $\text{Pa}$ |
| $\rho_f(T)$ | Temperature-dependent pore fluid density | $\text{kg/m}^3$ |

Fluid density incorporates volumetric thermal expansion $\alpha_f$ [$\text{K}^{-1}$] above the reference melting temperature $T_{\text{melt}}$:

$$\rho_f(T) = \rho_{f0} \max\left(0.1, 1.0 - \alpha_f (T - T_{\text{melt}})\right) \quad (T > T_{\text{melt}})$$

The temperature gradient creates buoyancy forces $(\rho_f(T) - \rho_{f0})\mathbf{g}$ that drive hydrothermal convection through permeable silicate crust. Fluid density is referenced to the melting point $T_{\text{melt}} = 273.0\text{ K}$ ($\rho_{f0} = 1000\text{ kg/m}^3$), while thermal expansion is applied to the pore fluid density $\rho_f(T)$ to drive relative Darcy percolation; solid grain density $\rho_s$ remains compositionally dependent on hydration state $X_W^s$. The code default $\alpha_f = 5\times 10^{-5}\text{ K}^{-1}$ provides an effective conservative baseline; users modeling pure liquid water can configure ambient ($2\times 10^{-4}\text{ K}^{-1}$) or hydrothermal ($5\times 10^{-4}\text{ K}^{-1}$) expansion via TOML inputs.

Dynamic fluid viscosity $\eta_f(T)$ decreases with temperature following an Arrhenius relation for liquid water:

$$\eta_f(T) = \begin{cases} \eta_{\text{ice}} & T \le T_{\text{melt}} \\ \max\left(\eta_{\text{min}}, \min\left(\eta_{\text{max}}, \eta_{f0} \exp\left[\frac{E_a}{R} \left(\frac{1}{T} - \frac{1}{T_0}\right)\right]\right)\right) & T > T_{\text{melt}} \end{cases}$$

where viscosity is referenced to $T_0 = 293.15\text{ K}$ ($20^\circ\text{C}$, $\eta_{f0} = 1.0\times 10^{-3}\text{ Pa}\cdot\text{s}$) with activation energy $E_a = 15.0\text{ kJ/mol}$ and gas constant $R$. This relation reproduces liquid water viscosity within about $13\%$ across $273\text{ to }373\text{ K}$ and provides an effective approximation across the liquid hydrothermal range ($273\text{ to }600\text{ K}$), where fluid mobility $k_\phi / \eta_f(T)$ increases by a factor of $5\times\text{ to }24\times$ (clamped to a maximum factor of $\eta_{f0}/\eta_{\text{min}} = 100\times$). Above water's critical point ($T > 647\text{ K}$), pore fluid transitions into the supercritical regime, where low-viscosity vapor mobility is represented by the numerical floor $\eta_{\text{min}} = 10^{-5}\text{ Pa}\cdot\text{s}$.

When internal devolatilization or thermal expansion generates fluid overpressures, pore fluid pressure $P_f$ can exceed total confining pressure $P_t$ plus rock tensile strength $\sigma_t$ (Terzaghi effective pressure $P_{\text{eff}} = P_t - P_f \le -\sigma_t$). In this tensile failure regime, macroscopic hydraulic fractures open, enhancing permeability:

$$k_\phi^{\text{eff}} = \min\left(k_\phi \cdot \left[1 + \kappa_{\text{frac}} \left(\frac{\max(0, -P_{\text{eff}} - \sigma_t)}{\sigma_t}\right)^\gamma\right], k_{\text{max}}\right)$$

where $\kappa_{\text{frac}} = 10^3$ is the default enhancement multiplier, $\gamma = 1.0$ is the scaling exponent, and $k_{\text{max}} = 10^{-9}\text{ m}^2$ is the permeability ceiling. This dynamic venting relieves local overpressures and routes hydrothermal fluids toward the planetesimal surface.

### 4. Coupled Fluid Mass Continuity
Conservation of pore fluid mass with fluid compressibility is:

$$\nabla \cdot \mathbf{q}_D = \frac{D \ln \phi}{Dt} + \phi \beta_f \frac{D P_f}{Dt}$$

where $\beta_f$ is the fluid compressibility [$\text{Pa}^{-1}$]. When `reaction.fluid_overpressure_coupling = true`, the solid continuity equation incorporates the solid matrix volumetric reaction rate $\text{DMP} = -\Gamma_{\text{mass}}/\rho_s^1$ [$1/\text{s}$] and the Darcy fluid continuity equation incorporates the fluid volumetric production rate $\text{DQPF} = +\Gamma_{\text{mass}}/\rho_f^1$ [$1/\text{s}$], so that the combined two-phase volume divergence equals $\text{DMP} + \text{DQPF} = \Gamma_{\text{mass}}(1/\rho_f^1 - 1/\rho_s^1)$. When `reaction.fluid_overpressure_coupling = false`, $\text{DQPF} = 0$ and $\text{DMP} = (1 - RV)/\Delta t$ represents the net volumetric strain rate.

---

## Poroelastic Constitutive Equations

`Erebus.jl` couples solid matrix and fluid compressibilities using linear poroelasticity theory:

### 1. Drained and Bulk Compressibility
The drained compressibility $\beta_d$ represents skeletal compliance under drained conditions ($P_f = 0$):

$$\beta_d = \frac{\beta_\phi + \beta_s}{1 - \phi}$$

where $\beta_\phi = \phi / G$ is the elastic pore compliance determined by porosity $\phi$ and the solid shear elastic modulus $G$ [$\text{Pa}$], and $\beta_s$ is the intrinsic solid grain compressibility [$\text{Pa}^{-1}$].

### 2. Biot-Willis Coefficient
The Biot-Willis coefficient $K_{\text{BW}}$ scales the coupling between total mechanical pressure and pore fluid pressure:

$$K_{\text{BW}} = 1 - \frac{\beta_s}{\beta_d}$$

In the incompressible solid grain limit ($\beta_s \to 0$), $K_{\text{BW}} \to 1$.

### 3. Skempton Coefficient
The Skempton coefficient $B$ quantifies the undrained pore pressure response to changes in total confining pressure:

$$B = \frac{\beta_d - \beta_s}{\beta_d - \beta_s + \phi (\beta_f - \beta_s)}$$

---

## Terzaghi Effective Stress and Failure Criteria

### 1. Effective Stress Decomposition
The Terzaghi effective stress tensor $\boldsymbol{\sigma}'_{\text{eff}}$ governs matrix deformation:

$$\sigma_{ij}'^{\text{eff}} = \sigma_{ij}' - P_{\text{eff}} \delta_{ij}$$

where $P_{\text{eff}} = P_t - P_f$ is the Terzaghi effective pressure, related to the solid skeleton pressure $P_s$ and total mixture pressure $P_t = (1 - \phi) P_s + \phi P_f$ by $P_{\text{eff}} = (1 - \phi)(P_s - P_f)$.

### 2. Mohr-Coulomb Plasticity and Tensile Failure
The yield stress $\sigma_{\text{yield}}$ is evaluated using a linear Drucker-Prager / Mohr-Coulomb criterion:

$$\sigma_{\text{yield}} = C + \mu P_{\text{eff}}$$

where $C$ is cohesion [$\text{Pa}$] and $\mu$ is the internal friction coefficient. If the effective pressure drops below the tensile strength $\sigma_t$:

$$P_{\text{eff}} \le -\sigma_t$$

tensile hydrofracturing occurs, limiting the sustainable pore overpressure.

### 3. Maxwell Viscoelastic Deviatoric Stress Evolution
Solid matrix deformation combines linear elasticity, characterized by the shear modulus $G$, and non-linear creep or plastic viscosity $\eta$, through a Maxwell viscoelastic constitutive relation:

$$\dot{\varepsilon}_{ij}' = \frac{1}{2\eta} \sigma_{ij}' + \frac{1}{2G} \frac{\mathcal{D}\sigma_{ij}'}{\mathcal{D}t}$$

Over a discrete computational timestep $\Delta t$, the updated deviatoric stress tensor is:

$$\sigma_{ij}' = 2 \eta_{\text{eff}} \dot{\varepsilon}_{ij}' + Z_{\text{visc}} \sigma_{ij}'^{(0)}$$

where $\eta_{\text{eff}} = \frac{\eta G \Delta t}{\eta + G \Delta t}$ is the effective viscoelastic viscosity, and $Z_{\text{visc}} = \frac{\eta}{\eta + G \Delta t}$ is the elastic stress memory factor. Subgrid stress relaxation on Lagrangian markers, controlled by $d_{\text{subgrids}}$, decays subgrid stress oscillations over the local Maxwell relaxation time, $\tau_{\text{Maxwell}} = \eta_{vp,m} / G_m$.

---

## Thermal Energy Conservation

Heat transport across the planetesimal is governed by the energy conservation equation:

$$\rho_{\text{total}} c_p \frac{\partial T}{\partial t} = \nabla \cdot (k \nabla T) + Q_{\text{fluid}} + Q_{\text{radiogenic}} + Q_{\text{adiabatic}} + Q_{\text{shear}} + \text{DHP} + Q_{\text{seg}} + Q_{\text{lat}}$$

| Symbol | Description | Units |
|:---|:---|:---|
| $c_p$ | Specific heat capacity (with melting latent heat buffer) | $\text{J}/(\text{kg}\cdot\text{K})$ |
| $k$ | Bulk thermal conductivity | $\text{W}/(\text{m}\cdot\text{K})$ |
| $Q_{\text{fluid}}$ | Pore fluid advection in the frame of the solid, $-(\rho c_p)_f\,\mathbf{q}_D \cdot \nabla T$, first-order upwind | $\text{W/m}^3$ |
| $Q_{\text{adiabatic}}$ | Adiabatic compression/decompression heating | $\text{W/m}^3$ |
| $Q_{\text{shear}}$ | Viscous shear, compaction and Darcy friction dissipation | $\text{W/m}^3$ |
| $\text{DHP}$ | Mineral dehydration reaction enthalpy transfer rate | $\text{W/m}^3$ |
| $Q_{\text{radiogenic}}$ | Total radiogenic heat production rate, from the phase powers in [Radiogenic Decay Kinetics](#Radiogenic-Decay-Kinetics) | $\text{W/m}^3$ |
| $Q_{\text{seg}}$ | Gravitational dissipation heating from metal segregation | $\text{W/m}^3$ |
| $Q_{\text{lat}}$ | Latent cooling rate from surface volatile sublimation | $\text{W/m}^3$ |

**Where this is checked.** [Spherical Heat Conduction](../validation/thermal_conduction.md) compares the temperature and radiogenic heating terms of this system with independent solutions.

### Radiogenic Decay Kinetics
Specific heat production from $^{26}\text{Al}$ and $^{60}\text{Fe}$ decay, per kg of bulk CI chondrite, is computed with the decay rate constant $\lambda = 1/\tau = \ln(2)/t_{1/2}$:

$$Q_{\text{al}}(t) = f_{\text{al}} \left(\frac{^{26}\text{Al}}{^{27}\text{Al}}\right)_0 E_{\text{al}} \frac{1}{\tau_{\text{al}}} \exp\left(-\frac{t}{\tau_{\text{al}}}\right)$$

$$Q_{\text{fe}}(t) = f_{\text{fe}} \left(\frac{^{60}\text{Fe}}{^{56}\text{Fe}}\right)_0 E_{\text{fe}} \frac{1}{\tau_{\text{fe}}} \exp\left(-\frac{t}{\tau_{\text{fe}}}\right)$$

where $\tau$ is the mean lifetime of each radioactive isotope. The abundances $f_{\text{al}}$ and $f_{\text{fe}}$ are given per kg of bulk CI chondrite, which holds a total iron mass fraction $X_{\text{CI}} = 0.182$ (`X_FE_REF_CHONDRITE`). Aluminium stays in the silicate. Iron-60 follows the iron atoms, so it sits in the metal and in any oxidised iron that stays in the silicate.

The split between the phases depends on how much metal the body holds. Let $w_{\text{m}}$ be the metal mass fraction of the body and $X_{\text{m}} = \min(w_{\text{m}}, X_{\text{CI}})$. With a `:metal` marker group, $w_{\text{m}}$ comes from `cfg.coreformation.Xfe_bulk` (a volume fraction, default `0.20`) through `metal_volume_to_mass_fraction`. Without the group, $w_{\text{m}} = X_{\text{CI}}$ and the metallic volume fraction comes from `chondritic_phi_fe`. The specific powers per kg of each phase are:

$$Q_{\text{al,silicate}}(t) = \frac{Q_{\text{al}}(t)}{1 - X_{\text{m}}}$$

$$Q_{\text{fe,metal}}(t) = \frac{Q_{\text{fe}}(t)}{X_{\text{CI}}}$$

$$Q_{\text{fe,silicate}}(t) = \frac{Q_{\text{fe}}(t)}{X_{\text{CI}}} \frac{X_{\text{CI}} - X_{\text{m}}}{1 - X_{\text{m}}}$$

This gives two regimes. If the metal holds no more iron than CI ($w_{\text{m}} \le X_{\text{CI}}$), the body is CI: the power per kg of bulk rock is $Q_{\text{al}} + Q_{\text{fe}}$, and the rest of the iron stays in the silicate. If the metal holds more iron than CI, the silicate carries no $^{60}\text{Fe}$ and the body holds extra metal, so the $^{60}\text{Fe}$ power grows with the metal while the power per kg of each phase stays at its CI value.

A marker with porosity $\phi$, metal volume fraction $\phi_{\text{fe}}$ (`Xfe_bulk[m]`), and wet silicate molar fraction $X_W^s$ has the volumetric heating

$$Q_{\text{radiogenic}} = (1 - \phi) \, f_{D,\text{vol}}(X_W^s) \left[ (1 - \phi_{\text{fe}}) \rho_s \left(Q_{\text{al,silicate}} + Q_{\text{fe,silicate}}\right) + \phi_{\text{fe}} \rho_{\text{metal}} Q_{\text{fe,metal}} \right]$$

where $\rho_s$ is `cfg.materials.rhosolidm`, the dry silicate reference density (default $3300\text{ kg/m}^3$), and $\rho_{\text{metal}}$ is `cfg.coreformation.rho_metal`.
Hydration adds structural water to the grain without adding $^{26}\text{Al}$ or $^{60}\text{Fe}$, so the decay power of a Lagrangian rock parcel must not change when the grain swells.
When `reaction.active = true` and `porosity.model` is not `:henke2012` (pore space filled with water or ice), $f_{D,\text{vol}}(X_W^s) = V_D^s / ((1 - X_W^s) V_D^s + X_W^s V_W^s)$ (`anhydrous_silicate_volume_fraction`) divides out this bound-water volume using the dry ($V_D^s$) and wet ($V_W^s$) solid molar volumes ([Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
Because the hydration step dilates the entire marker solid fraction without renormalizing `Xfe_bulk`, $f_{D,\text{vol}}$ multiplies the full solid bracket.
For the default start value $X_W^s = 0.5$, $f_{D,\text{vol}} \approx 0.81$; for fully hydrated rock ($X_W^s = 1$), $f_{D,\text{vol}} \approx 0.685$, so omitting it would inflate parcel heating by a factor of $1.46$.
When `reaction.active = false` or `porosity.model = :henke2012`, markers do not swell by hydration and keep the dry volumetric calibration $f_{D,\text{vol}} = 1$.

These concentrations belong to the body, not to a marker. For markers of equal volume, porosity and silicate density, the power does not change when metal moves between them. Three limits apply:

- The value of $w_{\text{m}}$ comes from `Xfe_bulk` only. Accreted markers use the same concentrations with their own `Xfe_bulk_accreted`, so an accreted shell whose metal fraction differs from `Xfe_bulk` does not follow the CI bulk budget.
- The metal mass fraction uses the density of the first solid phase, `rhosolidm[1]`.
- Redox and smelting change `Xfe_bulk[m]` from silicate iron. The metal then gains $^{60}\text{Fe}$ at the metal concentration, so these paths do not conserve the nuclide.

Over a discrete computational timestep $[t_n, t_n + \Delta t]$, each nuclide's heating rate is averaged over the step duration using the dimensionless factor $f_{\text{avg}}(\Delta t / \tau_i) = (1 - \exp(-\Delta t / \tau_i)) / (\Delta t / \tau_i)$:

$$\overline{Q}_i(t_n, \Delta t) = \frac{1}{\Delta t} \int_{t_n}^{t_n + \Delta t} Q_i(t)\,\mathrm{d}t = Q_i(t_n)\,\frac{1 - \exp(-\Delta t / \tau_i)}{\Delta t / \tau_i}$$

with a 4-term Taylor polynomial when $\Delta t / \tau_i < 10^{-8}$ and $\overline{Q}_i(t_n, 0) = Q_i(t_n)$.

**Where this is checked.** [Spherical Heat Conduction](../validation/thermal_conduction.md) checks radionuclide decay heating, and `test/test_reaction_pathways.jl` checks parcel power conservation across hydration.

### Mineral Hydration and Dehydration Reaction Enthalpy
Serpentinization and dehydration reactions exchange latent heat proportional to the reaction mass rate and the molar reaction enthalpy:

$$\text{DHP} = -\Gamma_{\text{mass}} \frac{\Delta h_{\text{rxn}}}{M_{\text{H}_2\text{O}}}$$

where $\Delta h_{\text{rxn}}$ is the molar reaction enthalpy [$\text{J/mol}$], $M_{\text{H}_2\text{O}} = 0.018015\text{ kg/mol}$ is the molar mass of water, and $\Gamma_{\text{mass}}$ [$\text{kg}\,\text{m}^{-3}\,\text{s}^{-1}$] is the rate at which solid silicate loses mass per unit reacted volume (positive for dehydration).
With subscript $0$ denoting the step-start marker state, subscript $1$ the reacted state, and $RV = \rho_{\text{bulk},1} / \rho_{\text{bulk},0}$ the bulk-density ratio (equal to the parcel volume ratio $V_0 / V_1$ at fixed parcel mass):

$$\Gamma_{\text{mass}} = \frac{\rho_0^s (1 - \phi_0) RV - \rho_1^s (1 - \phi_1)}{\Delta t}$$

Forward serpentinization requires liquid pore water ([Grimm and McSween, 1989](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
It proceeds only above $T_{\text{melt}}$ (`cfg.thermodynamics.tmfluidphase`, default $273\text{ K}$), while high-temperature serpentine breakdown reverses the reaction ([Ulmer and Trommsdorff, 1995](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
`reaction.hydration_mode` and `reaction.dehydration_mode` select the kinetic timescale law: `9` for a constant reaction time, `1` for Gaussian (hydration default), `2` for pseudo-Arrhenius ([Bland and Travis, 2017](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport), dehydration default), and `3` for Arrhenius ([Travis et al., 2018](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
At or below $T_{\text{melt}}$, pore water is solid ice and forward hydration is zero.
The frozen pore-ice density $\rho_{\text{ice}}$ (`cfg.thermodynamics.rho_ice`) defaults to $1000\text{ kg/m}^3$, matching liquid water so pore water mass does not jump at melting (natural crystalline ice has a density of about $917\text{ kg/m}^3$; set `rho_ice = 917.0` to use it).
Above $T_{\text{melt}}$, available pore water limits the reacted wet silicate molar fraction to $X_{W,\max}^s = \frac{(X_{\text{H}_2\text{O}}^t / X_D^t) V_{\text{H}_2\text{O}} - \xi_{\min} V_D^s}{V_{\text{H}_2\text{O}} + \xi_{\min}(V_W^s - V_D^s)}$.
Here $X_{\text{H}_2\text{O}}^t$ and $X_D^t$ are the bulk marker water and dry silicate molar fractions [-], $V_{\text{H}_2\text{O}}$, $V_D^s$, and $V_W^s$ are the pore-water, dry-silicate, and wet-silicate molar volumes [$\text{m}^3/\text{mol}$], and $\xi_{\min} = \phi_{\min}/(1 - \phi_{\min})$ keeps reacted porosity $\phi_1$ above the constant floor $\phi_{\min} = 10^{-4}$.
Hydration ($\Gamma_{\text{mass}} < 0$) releases exothermic heat ($\text{DHP} > 0$), whereas dehydration ($\Gamma_{\text{mass}} > 0$) absorbs endothermic heat ($\text{DHP} < 0$).
Each marker's reaction heat is interpolated to P-nodes with cell interpolation weight sum $\text{WTPSUM}$.

**Where this is checked.** [Hydrothermal Water-Rock Reactions](../reference/benchmarks/hydrothermal_reactions.md) and `test/test_reaction_pathways.jl` check reaction equilibrium, kinetics, enthalpy coupling, and water mass balance.

### Spherical Geometric Metric Weighting (2D Cartesian)
In 3D spherically symmetric coordinates with radius $r = \sqrt{(x - x_c)^2 + (y - y_c)^2}$, the heat flux divergence is:

$$\nabla_{\text{3D}} \cdot \mathbf{q} = \frac{1}{r^2} \frac{\partial}{\partial r}\left(r^2 q_r\right) = \frac{\partial q_r}{\partial r} + \frac{2}{r} q_r$$

In 2D Cartesian coordinates $(x, y)$, the divergence is:

$$\nabla_{\text{2D}} \cdot \mathbf{q} = \frac{\partial q_x}{\partial x} + \frac{\partial q_y}{\partial y} = \frac{\partial q_r}{\partial r} + \frac{1}{r} q_r$$

The difference between 3D spherical and 2D Cartesian divergence is:

$$\nabla_{\text{3D}} \cdot \mathbf{q} - \nabla_{\text{2D}} \cdot \mathbf{q} = \frac{1}{r} q_r = -\frac{k}{r} \frac{\partial T}{\partial r}$$

Solving spherical heat diffusion on the 2D Cartesian grid introduces the geometric metric term:

$$\rho_{\text{total}} c_p \frac{\partial T}{\partial t} = - \nabla_{\text{2D}} \cdot \mathbf{q} + Q_{\text{metric}} + Q_{\text{sources}}$$

where:

$$Q_{\text{metric}} = \frac{k}{r_{\text{eff}}^2} \left[ (x - x_c)\frac{\partial T}{\partial x} + (y - y_c)\frac{\partial T}{\partial y} \right]$$

| Symbol | Description | Units |
|:---|:---|:---|
| $Q_{\text{metric}}$ | Spherical geometric curvature heat source term | $\text{W/m}^3$ |
| $r_{\text{eff}}$ | Regularized radial distance from center: $\sqrt{(x - x_c)^2 + (y - y_c)^2 + \epsilon_r^2}$ | $\text{m}$ |
| $\epsilon_r$ | Core regularization radius: $\text{reg\_cells} \cdot \min(\Delta x, \Delta y)$ | $\text{m}$ |
| $(x_c, y_c)$ | Planetesimal centroid coordinates in domain | $\text{m}$ |

### Stefan-Boltzmann Surface Radiation Boundary Condition
The planetesimal surface radiates into surrounding disk gas according to the Stefan-Boltzmann law:

$$F_{\text{rad}} = \epsilon \sigma_{\text{SB}} \left( T_{\text{surf}}^4 - T_{\text{disk}}^4 \right)$$

Linearizing around $T_{\text{surf}}$ and $T_{\text{disk}}$:

$$F_{\text{rad}} = h_{\text{rad}} (T_{\text{surf}} - T_{\text{disk}})$$

$$h_{\text{rad}} = \epsilon \sigma_{\text{SB}} \left( T_{\text{surf}}^2 + T_{\text{disk}}^2 \right) \left( T_{\text{surf}} + T_{\text{disk}} \right)$$

At the rock-air boundary face between cell $(i, j)$ and neighbor $(i, j+1)$ across grid step $\Delta$, the harmonic series resistance between half-cell internal conduction and surface radiation yields the effective interface conductivity:

$$k_{\text{interface}}^{\text{eff}} = \frac{2 k_{\text{rock}} h_{\text{rad}} \Delta}{2 k_{\text{rock}} + h_{\text{rad}} \Delta}$$

| Symbol | Description | Units |
|:---|:---|:---|
| $F_{\text{rad}}$ | Surface radiative cooling heat flux | $\text{W/m}^2$ |
| $\epsilon$ | Surface thermal emissivity | - |
| $\sigma_{\text{SB}}$ | Stefan-Boltzmann constant: $5.670374419\times 10^{-8}$ | $\text{W}/(\text{m}^2\cdot\text{K}^4)$ |
| $h_{\text{rad}}$ | Linearized radiative transfer coefficient | $\text{W}/(\text{m}^2\cdot\text{K})$ |
| $k_{\text{interface}}^{\text{eff}}$ | Harmonic interface effective conductivity across boundary face | $\text{W}/(\text{m}\cdot\text{K})$ |
| $T_{\text{surf}}$ | Planetesimal surface boundary temperature | $\text{K}$ |
| $T_{\text{disk}}$ | Ambient nebular sink temperature | $\text{K}$ |

This formulation provides A-stability for the linearized implicit operator with a bounded, positive effective interface conductivity evaluated from the lagged surface temperature.

### Hydrothermal Subgrid Convection Closure
Subgrid convective circulation in porous rock aquifers and open fluid layers is closed through an effective thermal conductivity enhancement:

$$k_{\mathrm{eff}} = (1 - \gamma) k_{\mathrm{prev}} + \gamma \left[ (1 - w_{\mathrm{res}}) k_{\mathrm{target}} + w_{\mathrm{res}} k_{\mathrm{cond}} \right]$$

$$k_{\mathrm{target}} = \max\left(k_{\mathrm{cond}}, \mathrm{clamp}(Nu_{\mathrm{ramped}} \cdot k_{\mathrm{cond}}, k_{\mathrm{floor}}, k_{\mathrm{cutoff}})\right)$$

where:

$$Nu_{\mathrm{ramped}} = 10^{w_T \log_{10}(Nu)}$$

$$w_T = \mathrm{clamp}\left(\frac{\Delta T}{\Delta T_{\mathrm{min}}}, 0, 1\right)^2$$

$$\log_{10}(Nu) = (1 - w_\phi) \log_{10}(Nu_{\mathrm{porous}}) + w_\phi \log_{10}(Nu_{\mathrm{free}})$$

$$Nu_{\mathrm{porous}} = 1.0 + c_{\mathrm{porous}} \max\left(0.0, \frac{Ra_m}{Ra_{m,\mathrm{crit}}} - 1.0\right)$$

$$Nu_{\mathrm{free}} = \max\left(1.0, c_{\mathrm{free}} Ra^{1/3}\right)$$

$$Ra_m = \frac{\rho_f^2 c_{p,f} g \alpha_f K \Delta T H}{\mu_f k_{\mathrm{cond}}}, \quad Ra = \frac{\rho_f^2 c_{p,f} g \alpha_f \Delta T H^3}{\mu_f k_f}$$

The temperature ramp weight $w_T$ regularizes convective enhancement across the near-surface thermal boundary layer $\Delta T \le \Delta T_{\mathrm{min}}$. The porosity weight $w_\phi = \xi^2(3 - 2\xi)$ with $\xi = \mathrm{clamp}((\phi - \phi_{\mathrm{start}})/(\phi_{\mathrm{end}} - \phi_{\mathrm{start}}), 0, 1)$ smoothly transitions from porous Rayleigh-Darcy scaling to free-fluid Rayleigh scaling. The relaxation factor $\gamma \in (0, 1]$ damps enhancement relative to the baseline ($k_{\mathrm{prev}} = k_{\mathrm{cond}}$) or provides under-relaxation across iterative solver cycles. The resolution weight $w_{\mathrm{res}} = \mathrm{clamp}(Pe_{\mathrm{cell}} / Pe_{\mathrm{crit}}, 0, 1)$ with $Pe_{\mathrm{cell}} = v_{\mathrm{Darcy}} \Delta x / \kappa_f$ damps subgrid enhancement when fluid flow is resolved on the grid.

---

## Core Formation Drift-Flux Transport Equations

Metal segregation is governed by the conservative drift-flux transport equation for molten iron volume fraction $\phi_m$:

$$\frac{\partial \phi_m}{\partial t} + \nabla \cdot (\phi_m \mathbf{v}_{\text{matrix}}) + \nabla \cdot (\phi_m \mathbf{v}_{\text{seg}}) = 0$$

| Symbol | Description | Units |
|:---|:---|:---|
| $\phi_m$ | Volumetric concentration of molten metal | - |
| $\mathbf{v}_{\text{matrix}}$ | Bulk velocity of the silicate matrix/fluid mixture | $\text{m/s}$ |
| $\mathbf{v}_{\text{seg}}$ | Relative segregation drift velocity vector | $\text{m/s}$ |

The relative segregation velocity magnitude $v_{\text{seg}}$ transitions from porous Darcy percolation in solid rock ($F_m < F_{\text{settle\_start}}$) to Stokes droplet settling in magma oceans ($F_m > F_{\text{perc\_end}}$):

$$v_{\text{seg}}(F_m) = (1 - \xi) v_{\text{perc}} + \xi v_{\text{settle}}$$

where $\xi(F_m)$ is a $C^1$-continuous cubic Hermite polynomial weight based on the local silicate melt fraction $F_m$.

### Gravitational Dissipation Heating
The irreversible dissipation of gravitational potential energy during metal descent produces a local thermal source:

$$Q_{\text{seg}} = \Delta\rho \, g \, J$$

where $J$ is the volume flux density of metal that moves through the cell.

where $\Delta\rho = \rho_{\text{metal}} - \rho_{\text{silicate}}$ is the density contrast, $g$ is local gravity, and $\phi_m$ is the molten metal fraction. This source directly enters the thermal energy equation.

### Melt Segregation Sensible Heat Transfer
Silicate melt segregation transports sensible heat into receiver cells. When melt migrates from a donor cell at $T_{\text{donor}}$ into an adjacent receiver cell at $T_{\text{rec}}$, the receiver matrix thermally equilibrates with the incoming melt, receiving thermal energy:

$$\Delta H_{\text{rec}} = m_{\text{melt,in}} \, c_{p,\text{melt}} \, (T_{\text{donor}} - T_{\text{rec}})$$

where $m_{\text{melt,in}}$ is the incoming melt mass. Melt departs the donor cell at the donor cell's own temperature $T_{\text{donor}}$, preserving the intensive temperature of the donor matrix without spurious cooling.

---

## Self-Gravity Formulations

`Erebus.jl` supports two formulations for calculating the gravitational acceleration field $\mathbf{g} = (g_x, g_y)$ in `geometry.gravity_mode`:

### 1. 2D Poisson Formulation (`:poisson2d`)

This mode is not the default. Use it with `geometry.spherical_metric = false` for a 2-D disk.

The standard 2D Cartesian solver solves the Poisson equation for gravitational potential $\Phi$:

$$\nabla^2 \Phi = 4 \pi G \rho_{\text{scaled}}$$

where $\rho_{\text{scaled}} = (2/3) \rho$ applies the geometric correction factor to match the interior radial gravity gradient $(4/3) \pi G \rho r$ of a uniform sphere ([Gerya, 2019](../reference/bibliography.md#Primary-References)).
The gravitational acceleration is obtained from the gradient of potential at staggered velocity nodes:

$$g_x = -\frac{\partial \Phi}{\partial x}, \qquad g_y = -\frac{\partial \Phi}{\partial y}$$

**Physical limitation for differentiated bodies:** In 2D Cartesian geometry, the Poisson operator corresponds to infinite cylindrical mass distributions. Outside a central density anomaly of radius $r_c$, the 2D Green's function produces a logarithmic potential with gravitational acceleration decaying as $1/r$ rather than $1/r^2$. For a differentiated body with a dense core ($\rho_c$) and lighter mantle ($\rho_m$), the core-excess surface gravity is overpredicted by a factor of $R/r_c$, and the total surface gravity ratio relative to true 3D spherical gravity is:

$$\frac{g_{\text{poisson2d}}(R)}{g_{3D}(R)} \approx \frac{\rho_m R + (\rho_c - \rho_m) r_c^2 / R}{\rho_m R + (\rho_c - \rho_m) r_c^3 / R^2}$$

For a planetesimal with $r_c = 0.5 R$, $\rho_c = 7000\text{ kg/m}^3$, and $\rho_m = 3000\text{ kg/m}^3$, this overpredicts core-excess surface gravity by a factor of 2.0 and total surface gravity by 14.3%.

### 2. 3D Enclosed-Mass Formulation (`:enclosed_mass`)

This is the default mode.

To eliminate cylindrical artifacts in differentiated bodies, the enclosed-mass mode calculates the true spherically symmetric 3D mass distribution from Lagrangian markers. The domain is divided into $N_r = \text{gravity\_nr\_factor} \times N_x$ radial bins centered at $(x_c, y_c)$ up to the planet radius $R$:

$$M_{3D}(<r) = \sum_{r_m < r, \, \mathrm{tm}_m < 3} \rho_{(m)} A_m 2 r_m$$

where $A_m = dx_m dy_m$ is the marker area, $2 r_m$ is the out-of-plane geometric weight integrating the cylindrical cross-section to a spherical shell, $\rho_{(m)}$ is the marker bulk density, and sticky-air markers ($\mathrm{tm} \ge 3$) are excluded. The radial gravitational acceleration is computed as:

$$g(r) = \begin{cases}
g(r_1) \frac{r}{r_1}, & r < r_1 \\
\frac{G M_{3D}(<r)}{r^2}, & r_1 \le r \le R \\
\frac{G M_{\text{total}}}{r^2}, & r > R
\end{cases}$$

where $r_1 = R / N_r$ is the radius of the first radial bin. Inside the first bin ($r < r_1$), linear core regularisation guarantees $g(0) = 0$ without numerical singularity. The potential at the P nodes follows from radial integration inward from the boundary condition $\Phi(r_{\max}) = -G M_{\text{total}} / r_{\max}$:

$$\Phi(r) = \Phi(r_{\max}) - \int_r^{r_{\max}} g(r')\,dr'$$

This gives a potential well with minimum $\Phi(0) \approx -1.5 G M_{\text{total}} / R$ for a uniform sphere. Gravity at the staggered velocity nodes is the discrete gradient of this potential:

$$g_{x,(i,j)} = -\frac{\Phi_{(i,j+1)} - \Phi_{(i,j)}}{\Delta x}, \qquad g_{y,(i,j)} = -\frac{\Phi_{(i+1,j)} - \Phi_{(i,j)}}{\Delta y}$$

The discrete curl of this field is zero. Pressure can therefore balance gravity in a body with a radial density profile, and gravity alone drives no flow in such a body. A radial vector evaluated directly at the staggered nodes has a discrete curl of a few percent of $g / \Delta x$ near the surface, and this curl drives a false circulation.

The field uses only the enclosed mass $M_{3D}(<r)$ about the fixed point $(x_c, y_c)$ and leaves out the non-radial part of the mass distribution. When the density is not radially symmetric, for example a dense region on one side, the discrete sum of $\rho \mathbf{g}$ over the domain is therefore not zero. The self-gravity of an isolated body exerts no net force on it; left in place, this sum moves the body as a whole. After each gravity solve, `remove_net_body_acceleration!` subtracts the uniform acceleration

$$a_x = \frac{\sum_{V_x} \rho_x g_x}{\sum_{V_x} \rho_x}, \qquad a_y = \frac{\sum_{V_y} \rho_y g_y}{\sum_{V_y} \rho_y}$$

where the sums run over the $V_x$ and $V_y$ nodes that carry a momentum equation, with the same area weight as the momentum balance. The net body force in the 2-D momentum balance, which drives a rigid drift, is then zero. The same sum with the 3-D shell weight $2r$ used for $M_{3D}$ is not zero in general. The potential gains the matching linear term $a_x (x - x_c) + a_y (y - y_c)$, so $\mathbf{g} = -\nabla \Phi$ still holds on the grid; $\Phi$ is then the potential in the frame of the body. The `:poisson2d` mode does not apply this correction.

![Two-layer differentiated body self-gravity benchmark](../assets/gravity_two_layer_benchmark.png)

*Figure 1: Self-gravity radial acceleration and core-excess anomaly profiles for a differentiated two-layer body ($R = 50\text{ km}$, $r_c = 25\text{ km}$, $\rho_c = 7000\text{ kg/m}^3$, $\rho_m = 3000\text{ kg/m}^3$). (a) Total radial acceleration $g(r)$ comparing the analytical 3D spherical profile, the discrete marker enclosed-mass formulation (`:enclosed_mass`), and the 2D Cartesian Poisson solution (`:poisson2d`). (b) Core-excess gravity anomaly $g_{\text{excess}}(r) = g(r) - \frac{4}{3}\pi G \rho_m r$ outside the core ($r_c \le r \le R$), showing the 3D $1/r^2$ attenuation versus the 2D cylindrical $1/r$ excess.*




