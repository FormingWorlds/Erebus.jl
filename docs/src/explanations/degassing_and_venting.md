# Volatile Degassing, Cold Surface Venting, and Atmospheric Escape

This section documents the physical principles, governing equations, and numerical implementations for volatile release from planetesimal interiors, cold surface venting, disk dispersal transitions, and atmospheric loss in `Erebus.jl`.

---

## Physical Overview

Early planetesimals accrete volatile-rich components, including water ice and hydrated phyllosilicates (e.g., serpentine, saponite), prior to the establishment of global surface magma oceans. Internal heating from short-lived radionuclides ($^{26}\text{Al}$ and $^{60}\text{Fe}$) drives internal temperatures upward, triggering prograde metamorphic dehydration reactions at $400\text{ to }900\text{ K}$.

When internal dehydration occurs beneath a cold, solid crust, fluid pressure accumulates in the pore network. If pore pressure exceeds confining pressure and rock tensile strength, hydraulic fractures open, routing fluids toward the surface. Unlike magma ocean degassing (where volatiles partition between liquid silicate melt and an overlying vapor envelope according to pressure-dependent solubility laws), early volatile release across a cold solid lid is governed by porous Darcy drainage, cold-trap flash sublimation, and surface boundary conductance.

---

## Cold Surface Venting Mechanics

### 1. Leaky Robin Surface Drainage

At the permeable planetesimal-nebula boundary ($r = R_{\text{planet}}$), pore fluid escapes into the ambient environment. The surface venting flux $\mathbf{q}_{\text{vent}}$ [$\text{m/s}$] is modeled as a leaky Robin boundary condition:

$$q_{\text{vent}} = \frac{k_{\text{vent}}}{\eta_f} \frac{P_f - P_{\text{vent}}}{\Delta}$$

| Symbol | Description | Units | Default |
|:---|:---|:---|:---|
| $q_{\text{vent}}$ | Outward venting discharge flux | $\text{m/s}$ | - |
| $k_{\text{vent}}$ | Surface venting boundary permeability | $\text{m}^2$ | $1.0\times 10^{-11}$ |
| $\eta_f$ | Fluid dynamic viscosity at surface temperature | $\text{Pa}\cdot\text{s}$ | $1.0\times 10^{-3}$ |
| $P_f$ | Local pore fluid pressure in boundary cell | $\text{Pa}$ | - |
| $P_{\text{vent}}$ | Effective surface venting pressure | $\text{Pa}$ | - |
| $\Delta$ | Local grid spacing ($\Delta = \sqrt{\Delta x \Delta y}$) | $\text{m}$ | - |

In the staggered finite-difference hydromechanical system, this flux manifests as an effective fluid volumetric loss rate $S_{\text{vent}}$ [$\text{s}^{-1}$] on boundary rock cells:

$$S_{\text{vent}} = \frac{C_{\text{face}}}{\Delta} \max(0, P_f - P_{\text{vent}})$$

where $C_{\text{face}} = \frac{k_{\text{vent}}}{\eta_f \Delta} \times f_{\text{conductance}}$ is the face conductance.

### 2. Venting Activation Modes and Cold Lid Rupture

`Erebus.jl` supports two venting activation modes:

1. `:darcy_sink`: Porous drainage whenever pore fluid pressure exceeds venting pressure ($P_f > P_{\text{vent}}$).
2. `:hydrofracture_gated`: Venting activates only at tensile failure zones where Terzaghi effective pressure satisfies:
   $$P_{\text{eff}} = P_t - P_f \le -\sigma_t \iff P_f \ge P_t + \sigma_t$$
   where $P_t$ is total mechanical mixture pressure and $\sigma_t$ is rock tensile strength [$\text{Pa}$]. In this mode, an intact, non-fractured crust prevents venting until internal fluid overpressure breaches the lid.

### 3. Cryogenic Pore Ice Permeability Sealing

In cold nebular or post-dispersal environments ($T_{\text{surf}} < 273.15\text{ K}$), pore fluid freezes into water ice, clogging pores and reducing matrix permeability:

$$k_{\text{eff}}(T) = k_v \cdot \left[(1 - r_{\text{min}}) \exp\left(-\frac{T_{\text{freeze}} - T}{\Delta T_{\text{seal}}}\right) + r_{\text{min}}\right] \quad (T < T_{\text{freeze}})$$

| Parameter | Description | Value | Units |
|:---|:---|:---|:---|
| $T_{\text{freeze}}$ | Liquid-solid transition temperature | $273.15$ | $\text{K}$ |
| $\Delta T_{\text{seal}}$ | Sealing temperature interval | $10.0$ | $\text{K}$ |
| $r_{\text{min}}$ | Residual cryogenic permeability ratio | $1.0\times 10^{-6}$ | - |

When overpressures breach the lid ($P_{\text{eff}} \le -\sigma_t$), macroscopic hydrofractures cut through rock and ice, providing high-permeability pathways:

$$k_{\text{frac}}(P_{\text{eff}}) = \min\left(k_{\text{max}}, k_v \left[1 + \kappa_{\text{frac}} \left(\frac{-P_{\text{eff}} - \sigma_t}{\sigma_t}\right)^\gamma\right]\right)$$

This mechanism produces episodic cryovolcanic venting cycles: internal dehydration inflates pore pressure, breaches the cold lid, rapidly discharges volatiles, drops fluid pressure, and reseals the crust.

---

## Surface Ice Cold-Trap Thermodynamics

In cold nebular or vacuum environments, ambient pressure $P_{\text{amb}}$ is extremely low ($10^{-4}\text{ to }10\text{ Pa}$). When venting fluid arrives at a cold surface ($T_{\text{surf}} < 273.16\text{ K}$), liquid water flash-freezes into ice or sublimates directly into vapor.

The equilibrium vapor pressure of water ice $P_{\text{sat,ice}}$ [$\text{Pa}$] is computed via the integrated Clausius-Clapeyron equation anchored at the water triple point:

$$P_{\text{sat,ice}}(T) = P_0 \exp\left[-\frac{L_{\text{sub}}}{R_v}\left(\frac{1}{T} - \frac{1}{T_0}\right)\right]$$

| Parameter | Description | Value | Units |
|:---|:---|:---|:---|
| $T_0$ | Water triple-point temperature | $273.16$ | $\text{K}$ |
| $P_0$ | Water triple-point vapor pressure | $611.66$ | $\text{Pa}$ |
| $L_{\text{sub}}$ | Latent heat of ice sublimation | $2.83\times 10^6$ | $\text{J/kg}$ |
| $R_v$ | Specific gas constant for water vapor | $461.5$ | $\text{J/(kg}\cdot\text{K)}$ |

The effective boundary venting pressure $P_{\text{vent}}$ enforces the continuous solid-vapor cold-trap sublimation ceiling anchored at each volatile species' triple-point pressure $P_{\text{triple}}$ ($P_0 = 611.66\text{ Pa}$ for water):

$$P_{\text{vent}} = \max\left(P_{\text{amb}}, \min\left(P_{\text{sat}}(\text{species}, T_{\text{surf}}), P_{\text{triple}}(\text{species})\right)\right)$$

- At temperatures $T_{\text{surf}} < 150\text{ K}$, $P_{\text{sat,ice}} \ll 1\text{ Pa}$; the cold trap retains ice, and $P_{\text{vent}}$ is bounded below by $P_{\text{amb}}$.
- At temperatures $150\text{ K} \le T_{\text{surf}} < 273.16\text{ K}$, sublimating ice sets the local vapor back-pressure up to $P_0 = 611.66\text{ Pa}$.
- At temperatures $T_{\text{surf}} \ge 273.16\text{ K}$, `compute_water_vapor_pressure` follows the liquid-water saturation curve ([Buck, 1981](../reference/bibliography.md#Thermodynamics-Redox-Buffers-and-Gas-Speciation)) up to $22.064\text{ MPa}$ at $647.1\text{ K}$.
  On airless or low-pressure nebular surfaces ($P_{\text{amb}} < P_{\text{triple}}$) above the triple point, no stable surface ice or liquid lid exists to confine pore fluids, so `compute_venting_pressure` holds cold-trap back-pressure at $\max(P_{\text{amb}}, P_{\text{triple}}(\text{species}))$ ($611.66\text{ Pa}$ for water when $P_{\text{amb}} \le 611.66\text{ Pa}$).
  Supercritical hyper-volatiles ($\text{H}_2$, $\text{N}_2$, $\text{CO}$, $\text{CH}_4$) above their critical temperatures have zero condensation back-pressure ($P_{\text{vent}} = P_{\text{amb}}$).

---

## Protoplanetary Disk Dispersal & Solar Equilibrium

Planetesimals form embedded within gas-rich protoplanetary disks, where ambient temperature $T_{\text{disk}}(t)$ and gas pressure $P_{\text{amb,disk}}$ are maintained by disk accretion heating and stellar irradiation. Over $1\text{ to }5\text{ Myr}$, photoevaporation and disk clearing disperse nebular gas.

### 1. Dispersal Weight Evolution

The transition from nebular immersion to vacuum space is parameterized by a smooth sigmoid function centered at dispersal time $t_{\text{disp}}$:

$$w_{\text{disp}}(t) = \frac{1}{1 + \exp\left[-\frac{t - t_{\text{disp}}}{\Delta t_{\text{disp}}}\right]}$$

where $t_{\text{disp}}$ is the dispersal epoch [$\text{s}$] and $\Delta t_{\text{disp}}$ is the transition timescale [$\text{s}$].

### 2. Solar Radiative Equilibrium

Following disk clearing, the ambient thermal boundary condition transitions to solar radiative equilibrium $T_{\text{eq}}$ [$\text{K}$]:

$$T_{\text{eq}} = \left[\frac{(1 - A) L_\odot}{16 \pi \sigma_{\text{SB}} d^2}\right]^{1/4}$$

| Symbol | Description | Value / Source | Units |
|:---|:---|:---|:---|
| $A$ | Surface Bond albedo | $0.06$ (default, configurable) | - |
| $L_\odot$ | Solar luminosity | $3.828\times 10^{26}$ | $\text{W}$ |
| $\sigma_{\text{SB}}$ | Stefan-Boltzmann constant | $5.670374419\times 10^{-8}$ | $\text{W/(m}^2\cdot\text{K}^4)$ |
| $d$ | Orbital distance from Sun | $d_{\text{au}} \times 1.495978707\times 10^{11}$ | $\text{m}$ |

At $2.7\text{ AU}$ with default Bond albedo $A = 0.06$, the solar equilibrium temperature is approximately $166.8\text{ K}$ ($165.0\text{ K}$ for $A = 0.1$).

### 3. Ambient State Evolution

The time-dependent ambient temperature $T_{\text{amb}}(t)$ and pressure $P_{\text{amb}}(t)$ applied to surface radiation and venting boundaries are:

$$T_{\text{amb}}(t) = (1 - w_{\text{disp}}(t)) T_{\text{disk}}(t) + w_{\text{disp}}(t) T_{\text{eq}}$$

$$P_{\text{amb}}(t) = (1 - w_{\text{disp}}(t)) P_{\text{amb,disk}} + w_{\text{disp}}(t) P_{\text{amb,space}}$$

where $P_{\text{amb,space}} = 1.0\times 10^{-4}\text{ Pa}$ represents the interplanetary space pressure floor.

---

## Coupled Porosity Drainage and Sublimation Latent Cooling

### 1. Marker Porosity Depletion

Vented fluid drains directly from Lagrangian rock markers residing within surface boundary cells:

$$\frac{D\phi_m}{Dt} = -S_{\text{vent}}(\mathbf{x}_m)$$

$$\phi_m(t + \Delta t) = \max\left(\phi_{\text{min}}, \phi_m(t) - S_{\text{vent}}(\mathbf{x}_m) \Delta t\right)$$

The cumulative vented fluid mass $M_{\text{vent}}$ [$\text{kg}$] is tracked by summing drained marker fluid:

$$\Delta M_{\text{vent}} = \sum_{m \in \text{vent}} \rho_f \cdot \left(\phi_{m,\text{old}} - \phi_{m,\text{new}}\right) \cdot V_{\text{marker}}$$

where $V_{\text{marker}} = (x_{\text{size}} y_{\text{size}}) / N_{\text{markers}}$.

### 2. Sublimation Latent Heat Sink

Venting of volatile vapor carries latent heat of phase change $L_{\text{sub}}$, extracting thermal energy from the surface rock:

$$Q_{\text{lat}} = - L_{\text{sub}} \cdot \rho_f \cdot S_{\text{vent}} \quad [\text{W/m}^3]$$

This volumetric sink is incorporated into the right-hand side of the thermal energy balance equation:

$$\rho C_p \frac{\partial T}{\partial t} = \nabla \cdot (k \nabla T) + H_R + H_A + H_S + Q_{\text{lat}}$$

where $H_R$ is radiogenic heating, $H_A$ is adiabatic work, and $H_S$ is shear, compaction and Darcy friction heating.
Sublimation cooling acts as a strong thermostatic buffer, stabilizing surface crust against runaway heating while venting continues.

---

## Multi-Species Volatile Solubility and Organic Devolatilization

During planetesimal differentiation and internal melting, volatile elements partition between crystalline minerals, liquid silicate melt, and free hydrothermal pore fluids.

### 1. Silicate Melt Water Solubility Law

At crustal pressures ($P_f \le 100\text{ MPa}$), water dissolves primarily as hydroxyl ($\text{OH}^-$) ions in liquid silicate melt. The equilibrium saturation concentration follows the square-root law of [Burnham (1979)](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention) and [Dixon et al. (1995)](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention):

$$w_{\text{sat}}^{\text{H}_2\text{O}} = A_s \sqrt{\max(0, P_f \times 10^{-6})} \quad [\text{wt}\%]$$

where $A_s \approx 0.40\text{ wt}\%/\text{MPa}^{0.5}$ is a representative baseline coefficient for basaltic melts and $P_f$ is pore fluid pressure [$\text{Pa}$].

### 2. Multi-Species Nitrogen Solubility Under Reducing Conditions

Nitrogen exhibits a dual dissolution mechanism in silicate melts across physical molecular ($\text{N}_2$) and chemical nitride ($\text{N}^{3-}$) pathways. Two formulations are available via `nitrogen_law`:

- **[Dasgupta et al. (2022)](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention) (`:dasgupta2022`)**: Temperature- and composition-dependent solubility model (default for `VolatilesConfig`). Physical molecular dissolution depends on silicate melt major oxide composition ($x_{\text{SiO}_2}, x_{\text{Al}_2\text{O}_3}, x_{\text{TiO}_2}$), while chemical nitride dissolution incorporates total pressure $P_{\text{tot}}$ [$\text{GPa}$] and inverse temperature scaling ($5908 \sqrt{P_{\text{tot}}} / T$) alongside redox dependence ($1.6 \Delta\text{IW}$).
- **[Libourel et al. (2003)](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention) (`:libourel2003`)**: Reference magmatic parameterization (default for `MagmaOceanDegassingConfig`):

1. **Physical Molecular Dissolution ($\text{N}_2$)**: At oxidizing conditions, nitrogen dissolves as molecular dinitrogen, governed by Henry's law:
   $$w_{\text{phys}}^{\text{N}} = K_h \cdot f_{\text{N}_2} \quad [\text{ppm}]$$
   where $K_h = 0.40\text{ ppm/bar}$ is an illustrative baseline constant and $f_{\text{N}_2} = P_f \times 10^{-5}\text{ bar}$.

2. **Chemical Nitride Dissolution ($\text{N}^{3-}$)**: Under the reducing conditions typical of unoxidized planetesimal interiors ($\Delta\text{IW} \le 0$), nitrogen dissolves chemically as nitride ions:
   $$\frac{1}{2}\text{N}_2\text{(g)} + \frac{3}{2}\text{O}^{2-}\text{(melt)} \rightleftharpoons \text{N}^{3-}\text{(melt)} + \frac{3}{4}\text{O}_2\text{(g)}$$
   The chemical nitride saturation concentration scales inversely with oxygen fugacity:
   $$w_{\text{chem}}^{\text{N}} = (C_{\text{nitride}} \times 10^4) \sqrt{f_{\text{N}_2}} \cdot \left(\frac{f_{\text{O}_2}}{f_{\text{O}_2}^{\text{IW}}}\right)^{-3/4} \quad [\text{ppm}]$$
   where $C_{\text{nitride}} = 1.0\times 10^{-3}\text{ wt}\%/\text{bar}^{0.5}$ is the baseline chemical nitride capacity, and $f_{\text{O}_2} / f_{\text{O}_2}^{\text{IW}} = 10^{\Delta\text{IW}}$.

3. **Total Nitrogen Capacity**:
   $$w_{\text{total}}^{\text{N}} = w_{\text{phys}}^{\text{N}} + w_{\text{chem}}^{\text{N}} \quad [\text{ppm}]$$

When $\Delta\text{IW}$ decreases by $2$ (i.e., $f_{\text{O}_2}$ drops by two orders of magnitude, for example from $\text{IW}$ to $\text{IW}-2$), chemical nitride solubility increases by a factor of $10^{2.0 \times 0.75} = 10^{1.5} \approx 31.62$, rendering the melt a major reservoir for nitrogen storage during interior magma ocean episodes.

### 3. Iron-Wüstite Oxygen Fugacity Buffer

The 1-bar oxygen fugacity along the iron-wüstite buffer is evaluated following empirical calibrations ([O'Neill, 1988](../reference/bibliography.md#Thermodynamics-Redox-Buffers-and-Gas-Speciation); [Campbell et al., 2009](../reference/bibliography.md#Thermodynamics-Redox-Buffers-and-Gas-Speciation)):

$$\log_{10}(f_{\text{O}_2} [\text{bar}]) = 6.541 - \frac{28164}{T} + \Delta\text{IW}$$

where $T$ is local rock temperature in Kelvin. The default $\Delta\text{IW} = 0$ corresponds to neutral IW, while planetesimal interiors use reduced offsets such as $\Delta\text{IW} = -1.0$.

### 4. Primordial Organic Nitrogen Devolatilization

Carbonaceous chondrite parent bodies contain up to several hundred parts per million of primordial macromolecular organic nitrogen. During prograde radiogenic metamorphism ($400\text{ to }700\text{ K}$), thermal breakdown releases ammonia ($\text{NH}_3$) and molecular nitrogen ($\text{N}_2$) into the hydrothermal pore network.

This devolatilization yield $y(T) \in [0, 1]$ is parameterized as a continuous logistic transition:

$$y(T) = \frac{1}{1 + \exp\left[-\frac{T - T_{\text{devol}}}{\Delta T}\right]}$$

where $T_{\text{devol}} = 550.0\text{ K}$ is the characteristic devolatilization midpoint temperature and $\Delta T = 50.0\text{ K}$ is the thermal transition scale.

### 5. Multi-Component H-C-N-S Volatile Solubility and Saturation Limits

Beyond water and nitrogen, the complete volatile inventory includes carbon and sulfur species:

- Carbon dissolves as neutral CO and CH₄ in reduced melts ([Armstrong et al., 2015](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention); [Ardia et al., 2013](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention); [Yoshioka et al., 2019](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention)) and as carbonate in oxidized melts ([Dixon et al., 1995](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention)). Carbon gas fugacities are physically limited by graphite saturation ($a_{\text{C}} = 1$) via the heterogeneous equilibria of [French (1966)](../reference/bibliography.md#Thermodynamics-Redox-Buffers-and-Gas-Speciation) and [Holloway et al. (1992)](../reference/bibliography.md#Thermodynamics-Redox-Buffers-and-Gas-Speciation).
- Sulfur dissolves as sulfide (S²⁻) under reducing conditions and sulfate (SO₄²⁻) under oxidizing conditions ([Boulliung and Wood, 2022](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention); [Boulliung and Wood, 2023](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention); [Gaillard et al., 2021](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention)). Total dissolved sulfur is bounded by the Sulfur Content at Sulfide Saturation ([O'Neill and Mavrogenes, 2002](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention); [Smythe et al., 2017](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention)). When the sulfide saturation ceiling is enabled, dissolved sulfur is capped at this saturation limit.
- Homogeneous chemical equilibrium for the ten-species system (H₂, H₂O, CO, CO₂, CH₄, N₂, NH₃, H₂S, S₂, SO₂) includes graphite saturation clipping and exact elemental quadratic partitioning for nitrogen and sulfur.

The multi-species H-C-N-S solubility, speciation, and organic devolatilization routines are implemented in the physics module of `Erebus.jl` (`Erebus.Physics`). The simulation pipeline couples marker volatile exsolution to multi-species gas speciation, species-resolved atmospheric accumulation, and kinetic escape.

For benchmark comparisons across all four elemental systems, see the benchmark chapter [Multi-Species H-C-N-S Volatile Solubility, Speciation, and Saturation Ceilings](../reference/benchmarks/hcns_solubility.md).

---

## Thermodynamic Volatile Retention Floors and Low-Temperature Vent Drainage Coupling

### 1. Solid Matrix Volatile Retention Floors in Nominally Anhydrous Minerals

In classical melt solubility formulations ([Burnham, 1979](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention); [Dixon et al., 1995](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention)), volatile solubility in silicate melt scales with pressure as $S_{\text{eq}} \propto \sqrt{P}$ or $S_{\text{eq}} \propto P$. Under decompression toward near-vacuum surface environments ($P \to 0$), these classical parameterizations predict that all dissolved volatiles exsolve into the fluid or vapor phase. However, laboratory analyses of natural mantle xenoliths, meteorites, and high-pressure experiments demonstrate that crystalline silicates retain trace volatile concentrations in crystal lattice defects within nominally anhydrous minerals (NAMs: olivine, pyroxenes) and refractory carbonaceous grains ([Hirschmann et al., 2006](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention); [Peslier et al., 2017](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention); [Shcheka et al., 2006](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention); [Hirschmann, 2018](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention); [Li et al., 2013](../reference/bibliography.md#Volatile-Degassing-Solubility-and-Retention)).

To capture this physical behavior, `Erebus.jl` incorporates thermodynamic volatile retention floors. For each volatile species (H2O, C, N, S), a retention floor $C_{\text{ret}}$ defines the minimum volatile concentration retained in the solid matrix:

- **Nominally Anhydrous Minerals (NAMs) Exponential Decay** (`:nams_exponential`, default):
  $$C_{\text{ret}}(T) = \begin{cases} C_{\text{floor}}, & T \le T_{\text{solidus}} \\ C_{\text{floor}} \exp\left(-\frac{T - T_{\text{solidus}}}{\Delta T_{\text{ret}}}\right), & T > T_{\text{solidus}} \end{cases}$$
  where $\Delta T_{\text{ret}}$ is the characteristic temperature scale for melt extraction of lattice-bound volatiles.

- **Linear Melt Blend** (`:linear_melt_blend`):
  $$C_{\text{ret}}(F_m) = C_{\text{floor}} \max(0, 1 - F_m)$$
  where $F_m = F_{\text{melt}}$ is the silicate melt fraction.

- **Constant Floor** (`:constant_floor`):
  $$C_{\text{ret}}(T) = C_{\text{floor}}$$

### 2. Decompression Exsolution Clamping and Vacuum Preservation Invariant

When volatile exsolution is evaluated in marker particles, the total bulk volatile inventory $C_{\text{bulk}}$ partitions between the immovable retention floor $C_{\text{ret}}(T)$ and the mobile volatile concentration $C_{\text{mob}}$:

$$C_{\text{mob}} = \max\left(0, C_{\text{bulk}} - C_{\text{ret}}(T)\right)$$

The equilibrium melt solubility $S_{\text{eq}}(P, T)$ acts exclusively on this mobile fraction. The resulting dissolved concentration $C_{\text{sol}}$ and exsolved volatile concentration $C_{\text{exs}}$ are given by:

$$C_{\text{sol}} = C_{\text{ret}}(T) + \min\left(C_{\text{mob}}, S_{\text{eq}}\right)$$
$$C_{\text{exs}} = \max\left(0, C_{\text{mob}} - S_{\text{eq}}\right)$$

This formulation enforces two fundamental physical invariants:
1. **Vacuum Retention Floor Invariant**: As $P \to 0$ (implying $S_{\text{eq}} \to 0$), the exsolved concentration satisfies $C_{\text{exs}} \to C_{\text{mob}}$, while the dissolved concentration asymptotes to $C_{\text{sol}} \to C_{\text{ret}}(T) > 0$. Unphysical total degassing of cold crustal planetesimal rocks is strictly prevented.
2. **Sub-Floor Invariance**: When $C_{\text{bulk}} \le C_{\text{ret}}(T)$, mobile volatile concentration $C_{\text{mob}} = 0$, yielding $C_{\text{sol}} = C_{\text{bulk}}$ and $C_{\text{exs}} = 0$ identically, regardless of the local ambient pressure.

When marker decompression exsolution feeds directly into the aqueous Darcy pore-fluid reservoir (`magma_degassing.active = false`), only water ($\text{H}_2\text{O}$) transfers into marker porosity $\phi_m$, whereas carbon, nitrogen, and sulfur remain in the silicate matrix until extracted by magma ocean degassing or surface venting. For metal-bearing markers, the solid silicate density is weighted by the silicate volume fraction $\phi_{\text{sil}, m} = 1 - X_{\text{Fe,bulk}}[m]$. If the requested porosity increment $\Delta\phi_{\text{req}} = \Delta w_{\text{H}_2\text{O}} (\rho_{\text{sil}, m} / \rho_f)$ exceeds the available pore capacity $\Delta\phi_{\text{avail}} = \max(0, \phi_{\max} - \phi_m)$, the exsolved fraction scales by $f_{\text{accom}} = \Delta\phi_{\text{avail}} / \Delta\phi_{\text{req}}$ so that clamping at $\phi_{\max}$ retains unaccommodated volatiles in the solid matrix and conserves mass.

### 3. Low-Temperature Hydrothermal Venting and Mobile Volatile Drainage

During early planetesimal evolution, fluid release through porous Darcy flow and hydrofracture networks vents fluids into space or the surrounding nebula. In `Erebus.jl`, when surface venting is active ($S_{\text{vent}} > 0$) on marker particles, mobile dissolved volatiles drain at a rate proportional to the local venting volumetric sink rate:

$$\frac{d C_{\text{mob}}}{dt} = -S_{\text{vent}} \cdot C_{\text{mob}} \cdot \chi_{\text{vent}}$$

where $\chi_{\text{vent}}$ is the volatile venting extraction efficiency factor. Over a discrete computational timestep $\Delta t$, this linear kinetic equation integrates analytically:

$$C_{\text{mob}}(t + \Delta t) = C_{\text{mob}}(t) \exp\left(-S_{\text{vent}} \chi_{\text{vent}} \Delta t\right)$$

The updated bulk volatile concentration is reconstructed by adding the retained floor:

$$C_{\text{bulk}}(t + \Delta t) = C_{\text{ret}}(T) + C_{\text{mob}}(t + \Delta t)$$

The incremental mass of volatiles extracted from marker $m$ during the timestep is:

$$\Delta M_{\text{vent}, m} = \rho_m V_m \left[C_{\text{bulk}, m}(t) - C_{\text{bulk}, m}(t + \Delta t)\right]$$

When refractory organic pyrolysis (`update_pyrolysis!`) is active, evolved nitrogen, hydrogen, and unbuffered carbon gases are deposited onto the marker volatile arrays (`XNm`, `XH2Om`, `XCm`, and `X_graphite_m`), while redox-buffered pyrolysis gases (`nCO_m`, `nCO2_m`, and `nCH4_m`) are stored on `redox_props`. During surface venting drainage, `nCO_m`, `nCO2_m`, and `nCH4_m` drain alongside mobile dissolved volatiles using the same exponential decay factor $\exp(-S_{\text{vent}} \chi_{\text{vent}} \Delta t)$, contributing their elemental carbon and hydrogen masses to the vented volatile totals and `TransferRecord` log.

These increments are evaluated in 3D using the marker out-of-plane spherical integration length $w_{3\text{D}, m} = 2 r_m = 2 \sqrt{(x_m - x_c)^2 + (y_m - y_c)^2}$, and accumulated into cumulative species inventories ($M_{\text{vent}}^{\text{H2O}}$, $M_{\text{vent}}^{\text{C}}$, $M_{\text{vent}}^{\text{N}}$, $M_{\text{vent}}^{\text{S}}$). This mechanism couples low-temperature hydrothermal fluid discharge directly to marker chemistry while preserving solid retention floors against exhaustive depletion.

---

## Dehydration-Darcy Fluid Overpressure Coupling and Unified Venting Speciation

### 1. Two-Way Hydromechanical Dehydration Coupling

Prograde metamorphic dehydration of hydrated phyllosilicates (e.g., serpentine breakdown) generates free aqueous pore fluid. This fluid volume production rate $\Delta Q^f$ [$\text{s}^{-1}$] acts as a direct volumetric source term in the fluid continuity equation of the two-phase Stokes-Darcy system:

$$\nabla \cdot \mathbf{v}_D = \Delta Q^f - \frac{1 - \phi}{\rho_s} \frac{D\rho_s}{Dt} - \frac{\phi}{\rho_f} \frac{D\rho_f}{Dt}$$

where $\mathbf{v}_D = -\frac{k}{\eta_f} \nabla P_f$ is the Darcy filtration velocity.

In the condensed four-variable and six-variable hydromechanical linear system formulations, this source term enters the fluid pressure equation at pressure nodes $(i, j)$:

$$R_{\text{fluid}}(i, j) = \Delta Q^f(i, j) - \beta_{\text{eff}} \frac{P_f^{n+1} - P_f^n}{\Delta t}$$

When `ReactionConfig.fluid_overpressure_coupling = true`, prograde dehydration injects positive fluid volume production into the pore space. Because matrix permeability $k$ is finite, this generation drives local pore fluid pressure upward into strong overpressure pulses ($\Delta P_f > 0$). The steep fluid pressure gradient $\nabla P_f$ accelerates outward Darcy filtration toward the planetary surface.

### 2. Unified Surface Venting Water Mass Budget

Water released from the planetesimal surface couples both Darcy pore fluid drainage and near-surface mineral volatile drainage:

1. **Darcy Pore Fluid Drainage**: When surface Darcy venting is active, pore water discharging through surface Darcy sinks enters the venting flux:
   $$m_{\text{pore}} = \sum_m \rho_f \Delta\phi_m A_m w_{3\text{D}, m}$$
2. **Mobile Mineral Volatile Drainage**: When near-surface volatile retention drainage is active, lattice-bound water released from hydrated phyllosilicate markers provides an additional physical source:
   $$m_{\text{mineral}} = \sum_m \rho_m A_m \Delta X_m (1 - \phi_m) w_{3\text{D}, m}$$
where $w_{3\text{D}, m} = 2 r_m = 2 \sqrt{(x_m - x_c)^2 + (y_m - y_c)^2}$ and $A_m = \text{marker\_area}(\text{coords})$.

Because pore fluid (porosity $\phi$) and mineral lattice water ($X_{\text{H}_2\text{O}}$) are distinct physical reservoirs tracked on the markers, the total water mass entering surface speciation and atmospheric accumulation is additive:

$$m_{\text{H}_2\text{O}} = m_{\text{pore}} + m_{\text{mineral}}$$

This unified additive budget preserves both reservoirs and feeds all mobile water into dynamic chemical speciation alongside mobile C, N, and S.

### 3. Dynamic Gas Speciation Under Variable Oxygen Fugacity

Mobile elemental volatiles vented at the planetesimal surface ($m_{\text{H}_2\text{O}}$, $m_{\text{C}}$, $m_{\text{N}}$, $m_{\text{S}}$) are partitioned into chemical gas species via thermodynamic equilibrium speciation:

$$\mathbf{m}_{\text{species}} = \text{speciate\_vented\_volatiles}(m_{\text{H}_2\text{O}}, m_{\text{C}}, m_{\text{N}}, m_{\text{S}}, P_{\text{surf}}, T_{\text{surf}}, \Delta\text{IW})$$

Under reducing interior conditions ($\Delta\text{IW} \le 0$), water reacts with elemental carbon to generate substantial molecular hydrogen ($\text{H}_2$) and carbon monoxide ($\text{CO}$):

$$\text{C} + \text{H}_2\text{O} \rightleftharpoons \text{CO} + \text{H}_2$$

This multi-component speciation feeds directly into both coupled atmosphere evolution (`AtmosphereConfig`) and standalone multi-species hydrodynamic and crossover escape (`EscapeConfig`) to determine physical species inventories across all simulation modes.

---

## Magma Ocean Equilibrium Degassing and Atmospheric Coupling

When planetesimal temperatures exceed the silicate solidus, partial melting produces magma oceans. If `magma_degassing.active = true`, `Erebus.jl` calculates volatile partitioning between molten silicate and the gas phase.

### 1. Degassing Zone Activation Criterion

A marker particle participates in magma ocean degassing if it satisfies three physical conditions:

1. Radial position: $r_m^2 \ge (R_{\text{planet}} - d_{\text{degas}})^2$
2. Melt threshold: $F_m[m] \ge F_{\text{thresh}}$
3. Positive melt: $F_m[m] > 0.0$

Here $R_{\text{planet}}$ is the planetary radius, $d_{\text{degas}}$ is the maximum degassing depth, $F_m[m]$ is the marker melt fraction, and $F_{\text{thresh}}$ is `cfg.magma_degassing.F_melt_threshold`. This condition excludes unmolten interior markers and solid crust from the magma ocean degassing solver.

### 2. Mass-Weighted Melt Temperature

The equilibrium partitioning solver evaluates volatile solubility at the mass-weighted mean melt temperature:

$$T_{\text{melt,mean}} = \frac{\sum_m T_m m_{\text{melt}, m}}{\sum_m m_{\text{melt}, m}}$$

where $m_{\text{melt}, m} = m_{\text{sil}, m} F_m[m]$ is the silicate melt mass of marker $m$, with $m_{\text{sil}, m} = \rho_{\text{sil}} (1 - X_{\text{Fe,bulk}}[m]) V_m$. If the total melt mass or temperature sum is non-positive, the solver uses a defensive reference temperature of $1500.0\text{ K}$.

### 3. Melt-Scaled Retained Volatile Concentrations

The equilibrium degassing solver determines the equilibrium volatile concentration in the melt phase, $X_i^{\text{melt}}$ [$\text{wt}\%$ or $\text{ppm}$].
When graphite saturation occurs ($M_{\text{graphite}} > 0$), dissolved carbon remains in `XCm` while precipitated solid graphite is stored separately on `X_graphite_m` (or `nC_graphite_m` when `redox.active = true`).
Because marker arrays store bulk silicate volatile concentrations, the updated marker concentrations scale with local melt fraction:

$$X_i[m] = X_i^{\text{melt}} \cdot F_m[m], \quad i \in \{\text{H}_2\text{O}, \text{C}, \text{N}, \text{S}\}$$

This scaling preserves mass conservation across partially molten parcels. The bulk volatile mass in marker $m$ equals:

$$M_i[m] = m_{\text{sil}, m} X_i[m] = m_{\text{sil}, m} F_m[m] X_i^{\text{melt}} = m_{\text{melt}, m} X_i^{\text{melt}}$$

Solid residue retains zero excess volatile mass above its equilibrium melt fraction. Equilibrium partitioning evaluates signed exchange rates $\dot{M}_{\text{degas}, k} = (M_{\text{atm,eq}, k} - M_{\text{atm,cur}, k}) / \Delta t$, accommodating both net outgassing and net ingassing or chemical re-speciation between the magma ocean and the overlying atmosphere.

### 4. Gas Routing for Inactive Atmosphere Configurations

When the coupled atmosphere is inactive (`atmosphere.active = false`) and atmospheric escape is active (`escape.active = true`), the simulation routes degassing fluxes directly to the escape module. The escape solver evaluates kinetic or hydrodynamic loss for escaping species. Escaping mass transfers directly to $M_{\text{escaped}}$. Non-escaping species accumulate in the bulk atmospheric reservoir $M_{\text{atm,total}}$. This routing maintains global volatile conservation across all solver configurations.

### 5. Multi-Species Oxygen Inventory Accounting

The elemental oxygen inventory in `ElementInventory` accounts for all oxygen-carrying gas species:

$$M_{\text{O}} = M_{\text{H}_2\text{O}} \frac{M_{\text{O}}}{M_{\text{H}_2\text{O}}} + M_{\text{CO}} \frac{M_{\text{O}}}{M_{\text{CO}}} + M_{\text{CO}_2} \frac{2 M_{\text{O}}}{M_{\text{CO}_2}} + M_{\text{SO}_2} \frac{2 M_{\text{O}}}{M_{\text{SO}_2}}$$

where atomic and molecular masses follow standard stoichiometric values ($M_{\text{O}} = 15.9994$, $M_{\text{H}_2\text{O}} = 18.01528$, $M_{\text{CO}} = 28.010$, $M_{\text{CO}_2} = 44.010$, $M_{\text{SO}_2} = 64.066\text{ g/mol}$). This multi-species summation maintains elemental oxygen conservation between degassing, atmospheric speciation, and mantle redox buffers.

---

## Atmospheric Accumulation and Jeans Kinetic Escape

Volatiles released through cold surface venting or magma degassing collect above the solid surface, forming a transient or steady-state atmosphere. For low-mass planetesimals, thermal effusion (Jeans escape) strips this vapor envelope to space.

### 1. Escape Velocity and Thermal Velocity

The gravitational escape velocity $v_{\text{esc}}$ [$\text{m/s}$] at planetary radius $R$ [$\text{m}$] for a body of mass $M$ [$\text{kg}$] is:

$$v_{\text{esc}} = \sqrt{\frac{2 G M}{R}}$$

The most probable Maxwellian thermal velocity $v_{\text{th}}$ [$\text{m/s}$] of a gas species with molecular mass $m$ [$\text{kg}$] at exobase temperature $T_{\text{exo}}$ [$\text{K}$] is:

$$v_{\text{th}} = \sqrt{\frac{2 k_B T_{\text{exo}}}{m}}$$

where $G = 6.67430\times 10^{-11}\text{ m}^3/(\text{kg}\cdot\text{s}^2)$ and $k_B = 1.380649\times 10^{-23}\text{ J/K}$.

### 2. Jeans Parameter and Kinetic Escape Flux

The dimensionless Jeans parameter $\lambda$ represents the ratio of gravitational binding energy to thermal kinetic energy at the exobase:

$$\lambda = \left(\frac{v_{\text{esc}}}{v_{\text{th}}}\right)^2 = \frac{G M m}{k_B T_{\text{exo}} R_{\text{exo}}}$$

The classic kinetic Jeans escape flux $\Phi_{\text{Jeans}}$ [$\text{molecules}/(\text{m}^2\cdot\text{s})$] across the exobase radius $R_{\text{exo}}$ is given by [Jeans (1925)](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium):

$$\Phi_{\text{Jeans}} = \frac{n_{\text{exo}} v_{\text{th}}}{2 \sqrt{\pi}} (1 + \lambda) \exp(-\lambda)$$

where $n_{\text{exo}}$ is the number density of the species at the exobase [$\text{m}^{-3}$].

When $\lambda \ll 1$ (typical for small asteroids with $R < 100\text{ km}$ and $v_{\text{esc}} < 100\text{ m/s}$), thermal velocities exceed the escape velocity. Escape operates in the rapid effusion regime, and vented gases depart into the interplanetary medium within hours to weeks. Conversely, when $\lambda \gg 10$ (massive planetary embryos or giant planets), the exponential factor $\exp(-\lambda)$ suppresses kinetic escape, and vented volatiles accumulate into an enduring atmosphere.

### 3. Exobase Column Mass and Integrated Mass Loss Rate

At the exobase (where the vertical mean free path equals the atmospheric scale height $H = k_B T_{\text{exo}} / (m g)$), the gas number density is bounded above by the collision cross section $\sigma_{\text{coll}} = 3.0\times 10^{-19}\text{ m}^2$:

$$n_{\text{exo,max}} = \frac{1}{\sigma_{\text{coll}} H}$$

corresponding to an active exobase column mass (`compute_exobase_column_mass`):

$$M_{\text{exo,col}} = 4 \pi R_{\text{exo}}^2 \rho_{\text{exo,max}} H = \frac{4 \pi R_{\text{exo}}^2 m}{\sigma_{\text{coll}}}$$

Relating the active escaping column $\min(M_{\text{atm}}, M_{\text{exo,col}})$ to the rate coefficient $k_{\text{escape}} = \frac{v_{\text{th}}}{2 \sqrt{\pi} H} (1 + \lambda) \exp(-\lambda)$ [$\text{s}^{-1}$], the planetary mass loss rate $\dot{M}_{\text{escape}}$ [$\text{kg/s}$] satisfies:

$$\dot{M}_{\text{escape}} = k_{\text{escape}} \min\left(M_{\text{atm}}, M_{\text{exo,col}}\right)$$

In optically thin exospheres ($M_{\text{atm}} \le M_{\text{exo,col}}$), the loss rate scales linearly with $M_{\text{atm}}$. In collisionally thick atmospheres ($M_{\text{atm}} > M_{\text{exo,col}}$), the exobase saturates at $n_{\text{exo,max}}$ and the loss rate $k_{\text{escape}} M_{\text{exo,col}}$ is independent of surface pressure.

### 4. Atmospheric Mass Conservation and Evolution

The time evolution of atmospheric mass subject to surface venting flux $\dot{M}_{\text{vent}}$ [$\text{kg/s}$] and exobase-bounded escape is governed by the piecewise-linear differential equation:

$$\frac{d M_{\text{atm}}}{dt} = \dot{M}_{\text{vent}} - k_{\text{escape}} \min\left(M_{\text{atm}}, M_{\text{exo,col}}\right)$$

In the 2D Cartesian cross-sectional domain, marker fluid drainage evaluates using each marker's out-of-plane spherical integration length $w_{3\text{D}, m} = 2 r_m = 2 \sqrt{(x_m - x_c)^2 + (y_m - y_c)^2}$. The 3D surface venting flux evaluates as $\dot{M}_{\text{vent}} = \Delta M_{\text{vent,3D}} / \Delta t$; this ensures that atmospheric inventory $M_{\text{atm}}$ has units of kilograms and surface pressure evaluates in true Pascals.

For a constant computational timestep $\Delta t$, `evolve_atmospheric_species_inventory` integrates the piecewise-linear equation analytically across thin ($M_{\text{atm}} \le M_{\text{exo,col}}$) and thick ($M_{\text{atm}} > M_{\text{exo,col}}$) regimes, computing the exact crossing time $t_{\text{cross}} \in (0, \Delta t)$ whenever the trajectory crosses $M_{\text{exo,col}}$. Within the thin regime, the analytical solution yields:

$$M_{\text{atm}}(t + \Delta t) = M_{\text{atm}}(t) \exp(-x) + \frac{\dot{M}_{\text{vent}}}{k_{\text{escape}}} \left[1 - \exp(-x)\right]$$

where $x = k_{\text{escape}} \Delta t$. For small loss rates ($x < 10^{-6}$), numerical precision is preserved via a Taylor expansion:

$$\frac{1 - \exp(-x)}{k_{\text{escape}}} = \Delta t \left(1 - \frac{x}{2} + \frac{x^2}{6}\right)$$

Within the thick regime ($M_{\text{atm}} > M_{\text{exo,col}}$), the inventory evolves at constant net rate $\dot{M}_{\text{net}} = \dot{M}_{\text{vent}} - k_{\text{escape}} M_{\text{exo,col}}$. The cumulative mass lost to space during the step is determined from exact conservation:

$$\Delta M_{\text{escaped}} = M_{\text{atm}}(t) + \dot{M}_{\text{vent}} \Delta t - M_{\text{atm}}(t + \Delta t)$$

### 5. Surface Pressure Boundary Feedback

The accumulated atmospheric mass exerts a downward hydrostatic column pressure at the planetesimal surface:

$$P_{\text{atm}} = \frac{M_{\text{atm}} g}{4 \pi R_{\text{planet}}^2}$$

where $g = G M_{\text{planet}} / R_{\text{planet}}^2$. In the coupled hydromechanical system, this atmospheric pressure contributes to the effective ambient boundary pressure:

$$P_{\text{amb,eff}} = P_{\text{amb}} + P_{\text{atm}}$$

When substantial atmospheres accumulate, $P_{\text{amb,eff}}$ opposes ongoing boiling and venting, naturally throttling further surface volatile discharge. In the explicit time-advancement scheme of `Erebus.jl`, surface atmospheric pressure $P_{\text{atm}}$ is evaluated from the previous step atmospheric inventory, lagging the hydromechanical solve by one timestep in an operator-split fashion. Within the 2D Stokes-Darcy simulation loop, marker fluid drainage and volatile exsolution feed species-resolved atmospheric inventories ($M_{\text{atm}}^{\text{species}}$) for the 10-species gas mixture. Multi-species kinetic escape is evaluated for each volatile species using its molecular mass, with a cubic Hermite transition between sound-speed blow-off and kinetic Jeans effusion, tracking cumulative escaped masses ($M_{\text{escaped}}^{\text{species}}$) across timesteps.

---

## Dehydration Source Coupling and Adaptive Timestepping

When metamorphic dehydration reactions occur in the deep planetesimal interior, bound hydroxyl groups convert into pore fluid. The reaction creates a local volumetric fluid source $\text{DQPF}$ [$\text{s}^{-1}$] on the staggered finite-difference grid:

$$\text{DQPF}_{i, j} = \frac{\rho_s}{\rho_f} \frac{\Delta X_w}{\Delta t_{\text{rxn}}}$$

### 1. Unscaled Stokes-Darcy Continuity Injection

In the hydromechanical Stokes-Darcy formulation, the fluid continuity equation on interior pressure nodes $(i, j)$ satisfies:

$$\nabla \cdot \mathbf{q}_D - \frac{P_t - P_f}{\eta_\phi (1 - \phi)} + \beta_d K_{\text{bw}} \left(\frac{1}{K_{\text{sk}}} \frac{\partial P_f}{\partial t} - \frac{\partial P_t}{\partial t}\right) = \text{DQPF}_{i, j}$$

In the discrete linear system $L \mathbf{S} = \mathbf{R}$, the fluid continuity row $k_{pf} = ((j - 1) N_{y1} + i - 1) \cdot 6 + 6$ carries SI physical units of inverse seconds ($\text{s}^{-1}$). The fluid generation rate $\text{DQPF}$ enters directly on the right-hand side vector:

$$R[k_{pf}] \leftarrow R[k_{pf}] + \text{DQPF}[i, j]$$

This term does not receive $K_{\text{cont}}$ matrix scaling, because numerical pressure conditioning operates on the matrix diagonals rather than the physical divergence balance.

### 2. Reaction CFL Timestep Bound

To prevent unphysical pore fluid pressure spikes and numerical instability during rapid dehydration events, the adaptive timestep algorithm enforces a reaction CFL constraint alongside advective and compaction limits:

$$\Delta t_{\text{rxn}} = c_{\text{rxn}} \frac{\Delta \phi_{\text{max}}}{\max_{i, j} |\text{DQPF}_{i, j}|}$$

where $c_{\text{rxn}} = 0.5$ is the reaction Courant number and $\Delta \phi_{\text{max}}$ is the maximum allowable porosity increment per timestep (typically $0.01$). The simulation timestep is bounded by:

$$\Delta t = \min\left(\Delta t_{\text{adv}}, \Delta t_{\text{compaction}}, \Delta t_{\text{thermal}}, \Delta t_{\text{rxn}}\right)$$

---

## Thermodynamic Speciation of Vented Volatiles

During surface venting and volcanic degassing, volatiles exsolve from the solid matrix into ambient gas. When `speciation_active = true` in `VolatilesConfig`, `Erebus.jl` evaluates multi-element thermodynamic speciation using elemental inventories and redox buffers.

### 1. Element Inventory Delivery and Source Speciation

Source volatile releases from Lagrangian markers are structured as typed `ElementInventory` parcels containing $(M_{\text{H}}, M_{\text{C}}, M_{\text{N}}, M_{\text{S}}, M_{\text{O}})$. Source speciation evaluates at local marker temperature $T_{\text{surf}}$, ambient surface pressure $P_{\text{surf}}$, and mantle oxygen fugacity $\Delta\text{IW}$:

```julia
species, m_graphite, dO_buffer = speciate_vented_volatiles(elem, P_surf, T_surf, delta_iw)
```

The returned equilibrium gas species and excess graphite conserve H, C, N, and S to floating-point precision ($< 10^{-12}$). The net oxygen exchanged with the interior rock buffer satisfies:

$$\Delta O_{\text{buffer}} = \sum_{k} O_{\text{species}, k} - M_{\text{O,elem}}$$

- Under reducing conditions ($\Delta\text{IW} < 0$), vented gases are dominated by reduced species ($\mathrm{H_2, CH_4, CO}$).
  Stripping oxygen from injected water returns oxygen to the rock buffer ($\Delta O_{\text{buffer}} < 0$), and surface venting credits $-\Delta O_{\text{buffer}}$ to `atm_state.dO_buffer` so closed-system oxygen balance holds across rock, gas, and escaped reservoirs.
- Under oxidizing conditions ($\Delta\text{IW} > 0$), bonded oxygen from the rock buffer shifts speciation toward oxidized species ($\mathrm{H_2O, CO_2, SO_2}$), drawing oxygen from the rock buffer ($\Delta O_{\text{buffer}} > 0$).
- When carbon exceeds the graphite saturation ceiling ($a_{\mathrm{C}} = 1$), precipitated carbon is retained on source silicate markers in `redox.nC_graphite_m` [$\mathrm{mol\ C / kg\ silicate}$] when `redox.active = true` or in `volatiles.X_graphite_m` [$\mathrm{kg\ C / kg\ silicate}$] otherwise, rather than re-entering dissolved melt carbon `XCm`.

### 2. Mineral Buffer Oxygen Exchange

The net oxygen exchanged $\Delta O_{\text{buffer}}$ couples directly to the mantle redox state through `apply_buffer_oxygen!`. The reaction transfers oxygen between the $\mathrm{FeO}$ and $\mathrm{Fe}_3\mathrm{O}_4$ mineral reservoirs:

$$3\,\mathrm{FeO} + \frac{1}{2}\,\mathrm{O}_2 \rightleftharpoons \mathrm{Fe}_3\mathrm{O}_4$$

For source markers with weights $w_m$ ($\sum_m w_m = 1$), drawing oxygen into the gas ($\Delta O_{\text{buffer}} > 0$) reduces magnetite to wüstite in exact stoichiometry:

$$\Delta M_{\mathrm{Fe}_3\mathrm{O}_4, m} = -w_m \cdot \Delta O_{\text{buffer}} \cdot \left(\frac{M_{\mathrm{Fe}_3\mathrm{O}_4}}{M_{\mathrm{O}}}\right)$$

$$\Delta M_{\mathrm{FeO}, m} = +w_m \cdot \Delta O_{\text{buffer}} \cdot \left(\frac{3 M_{\mathrm{FeO}}}{M_{\mathrm{O}}}\right)$$

where $M_{\mathrm{Fe}_3\mathrm{O}_4} / M_{\mathrm{O}} = 231.533 / 15.9994$ and $3 M_{\mathrm{FeO}} / M_{\mathrm{O}} = 215.535 / 15.9994$. Total iron and oxygen mass across the markers and the gas parcel are conserved to $10^{-12}$. If the requested buffer exchange would reduce either $\mathrm{FeO}$ or $\mathrm{Fe}_3\mathrm{O}_4$ below zero, the routine throws a `DomainError`.

### 3. Closed-System Atmospheric Speciation

Volatiles residing in the atmosphere form a closed thermodynamic reservoir.
The atmospheric state stores gas-phase elemental masses in `atm_state.elem` and precipitated atmospheric graphite in `atm_state.m_graphite` (excluded from gas surface pressure $P_{\text{surf}}$), evaluating equilibrium gas speciation through `speciate_closed_system`:

```julia
species, log10_fO2, excess_O, m_graphite = speciate_closed_system(elem, T_surf, P_surf)
```

The routine determines the atmospheric equilibrium oxygen fugacity $\log_{10} f\mathrm{O}_2$ via a bracketed root find solving:

$$F(\log_{10} f\mathrm{O}_2) = \sum_{k} O_{\text{species}, k}(f\mathrm{O}_2) - M_{\text{O,elem}} = 0$$

Inside each iteration, `solve_chnos_speciation` evaluates 10-species gas partial pressures subject to the [French (1966)](../reference/bibliography.md#Thermodynamics-Redox-Buffers-and-Gas-Speciation) carbon-monoxide-dioxide-graphite saturation ceiling.
When carbon exceeds gas-phase oxygen and hydrogen capacity, excess carbon precipitates into `atm_state.m_graphite` so all five volatile elements (H, C, N, O, S) satisfy relative mass conservation ($< 10^{-10}$ away from the trace-hydrogen graphite boundary, guarded at $\max(10^{-6}, 10\,\text{tol})$ relative).
If $M_{\text{O,elem}}$ exceeds maximum stoichiometric oxidation capacity (`H2O`, `CO2`, `SO2`) when `handle_excess_O = false`, the solver throws a `ConvergenceError`.

---

## Convex Active-Set Multi-Species Atmospheric Escape Closure

When planetesimals lose their atmospheres during or after disk clearing, stellar irradiation or internal heat drives hydrodynamic escape. In multi-component gas envelopes, light escaping species exert upward drag forces on heavier species through neutral collisions. Classical escape treatments ([Zahnle and Kasting, 1986](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium)) consider only binary mixtures with a dominant hydrogen carrier. `Erebus.jl` implements the general convex active-set multi-species hydrodynamic escape closure formulated by [Attia and Lichtenberg (2026)](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium), resolving arbitrary $N$-component atmospheric mixtures without assuming a dominant carrier gas.

### 1. Multi-Component Momentum Balance

In an $N$-component atmospheric flow subject to gravity and inter-species friction, momentum conservation for species $j$ follows the 1D Burgers-Stefan-Maxwell diffusion relations ([Burgers, 1969](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium); [Zahnle and Kasting, 1986](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium); [Attia and Lichtenberg, 2026](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium)):

$$-\frac{k_B T}{m_j} \frac{d \ln y_j}{d r} - g(r) - \sum_{k \ne j} \frac{k_B T}{b_{jk}} \frac{y_k}{m_j} (u_j - u_k) = 0$$

where $y_j$ is the local mole fraction, $u_j$ is the bulk radial velocity, and $b_{jk} = n D_{jk}$ is the binary diffusion parameter [$\text{m}^{-1}\text{s}^{-1}$]. 

Defining the drift variables $w_j = \Phi_j / X_j$ [$\text{m}^{-2}\text{s}^{-1}$], where $\Phi_j$ is the number escape flux and $X_j$ is the base mole fraction, the coupled momentum equations reduce to:

$$\sum_{k \ne j} \frac{X_k}{b_{jk}} (w_j - w_k) + \frac{m_j g}{k_B T} = C$$

where $C$ is a separation constant representing the asymptotic density scale height parameter.

### 2. Active-Set Quadratic Dissipation Minimization

Total mass conservation requires that the sum of individual species mass fluxes equals the total hydrodynamic base mass flux $\phi_{\text{base}}$ [$\text{kg}/(\text{m}^2\cdot\text{s})$]:

$$\sum_{j=1}^N m_j X_j w_j = \phi_{\text{base}}$$

Because individual species escape fluxes must remain non-negative ($w_j \ge 0$), the physical flux distribution corresponds to the unique minimum of inter-species frictional dissipation subject to non-negativity constraints ([Attia and Lichtenberg, 2026](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium)):

$$\min_{\mathbf{w} \ge 0} \frac{1}{4} \sum_{j=1}^N \sum_{k=1}^N \frac{X_j X_k}{b_{jk}} (w_j - w_k)^2 + \sum_{j=1}^N \frac{m_j g}{k_B T} X_j w_j \quad \text{subject to} \quad \sum_{j=1}^N m_j X_j w_j = \phi_{\text{base}}$$

The active set $\mathcal{A} \subseteq \{1, \dots, N\}$ designates escaping species ($w_j > 0$), while the inactive retained set $\mathcal{R}$ designates gravitationally bound species ($w_k = 0$).

For a candidate active set $\mathcal{A}$, the linear Karush-Kuhn-Tucker (KKT) equality system is:

$$\sum_{i \in \mathcal{A}, i \ne j} \frac{X_i}{b_{ij}} (w_j - w_i) + w_j \sum_{k \in \mathcal{R}} \frac{X_k}{b_{jk}} - C = -\frac{m_j g}{k_B T}, \quad \forall j \in \mathcal{A}$$

$$\sum_{j \in \mathcal{A}} m_j X_j w_j = \phi_{\text{base}}$$

For retained species $k \in \mathcal{R}$, stability requires satisfaction of the retention criterion:

$$R_k = \sum_{i \in \mathcal{A}} \frac{X_i w_i}{b_{ik}} - \left(\frac{m_k g}{k_B T} - C\right) \le 0, \quad \forall k \in \mathcal{R}$$

If $R_k > 0$ for any retained species, that species violates gravitational retention and enters the active set $\mathcal{A}$. The active-set iteration terminates in a finite number of steps, yielding the unique global solution for individual escape fluxes $\Phi_j = X_j w_j$.

### 3. Binary Diffusion Parameters and Scaling Laws

The binary diffusion parameter $b_{ij}(T) = n D_{ij}$ [$\text{m}^{-1}\text{s}^{-1}$] scales with temperature according to kinetic theory:

$$b_{ij}(T) = b_{ij}(T_{\text{ref}}) \left(\frac{T}{T_{\text{ref}}}\right)^s$$

with reference temperature $T_{\text{ref}} = 1000\text{ K}$ and temperature exponent $s = 0.75$.

`Erebus.jl` incorporates:
1. **91 atomic pairs** from Data S1 of [Attia and Lichtenberg (2026)](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium), spanning H, He, C, N, O, Ne, Na, Mg, Si, S, Ar, Fe, Kr, and Xe.
2. **Molecular pairs** from [Zahnle and Kasting (2023)](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium) and [Marrero and Mason (1972)](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium) for volatile gas mixtures ($\mathrm{H_2, H_2O, CO, CO_2, CH_4, N_2, NH_3, O_2, H_2S, SO_2, S_2}$).
3. **Reduced-mass and diameter scaling** for untabulated species pairs following [Zahnle and Kasting (2023)](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium) Eq. 10:
   $$b_{ij}(1000\text{ K}) = b_{\text{anchor}} \sqrt{\frac{\mu_{\text{anchor}}}{\mu_{ij}}} \left(\frac{d_{\text{anchor}}}{d_i + d_j}\right)^2$$
   anchored to the $\mathrm{H_2}$ and $\mathrm{CO_2}$ reference pair ($b_{\text{anchor}} = 4.09\times 10^{21}\text{ m}^{-1}\text{s}^{-1}$, $d_{\mathrm{H}_2} = 289\text{ pm}$, $d_{\mathrm{CO}_2} = 330\text{ pm}$).

### 4. Linear System Solution

For each candidate active set $\mathcal{A}$, `Erebus.jl` solves the fixed-active KKT equality system $M \mathbf{y} = \mathbf{r}$ directly with Gaussian elimination ($M \backslash \mathbf{r}$), obtaining the drift velocities $\mathbf{w}_{\mathcal{A}}$ and scale factor $C$ before checking retention stability $R_k \le 0$ for inactive species.

### 5. Classical Limits and Conservation Properties

The convex active-set closure satisfies several exact analytical limits:
- **Binary Crossover Equivalence**: In a binary mixture ($N = 2$), the solution matches the analytical crossover mass and drag equations of [Hunten et al. (1987)](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium) and [Zahnle and Kasting (1986)](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium).
- **Ternary Analytic Reduction**: In a three-component mixture ($N = 3$), the solution reproduces the limiting flux relations of [Zahnle et al. (1990)](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium) and matches numerical integrations of [Gu and Chen (2023)](../reference/bibliography.md#Coupled-Atmospheres-Gas-Envelopes-and-Radiative-Equilibrium).
- **Strict Mass Conservation**: The sum of escaping species mass fluxes identically satisfies $\sum_{j=1}^N m_j \Phi_j = \phi_{\text{base}}$ whenever $\phi_{\text{base}} > 0$.
- **Carrier Independence**: The closure operates on any mixture composition. When hydrogen is absent or exhausted, the model continues to partition escape across the remaining volatile inventory.

---

## Initial Multi-Species Volatile and Refractory Inventories

When multi-species volatile mixtures (`volatile_mixture.active`) or refractory elements (`refractory.active`) are active, planet rock markers inside the planetesimal domain (`tm < 3`) are initialized with primordial concentrations:
- Cryogenic ice species ($\mathrm{H_2O, NH_3, CO_2, CO, CH_4, N_2, H_2S, PH_3}$) populate the `hcnspo` marker ice arrays (`X_ice_*_m`).
- Refractory elemental species ($\mathrm{C, S, N, P, H}$) populate the `hcnspo` refractory arrays (`X_refr_*_m`).
- Sticky-air markers (`tm == 3`) outside the planetesimal boundary remain unpopulated at $0.0$.

During subsequent thermomechanical evolution, these inventories participate in metamorphic dehydration, hydrothermal circulation, multi-component solubility partitioning, and cold surface venting.

**Where this is checked.** [Volatile Transport, Partitioning, Degassing, and Escape](../validation/volatile_transport.md) checks coupled core partitioning, magma-ocean degassing, serpentine venting, and crossover escape.

For full citations and DOIs, see the [Bibliography and Citations](../reference/bibliography.md).

