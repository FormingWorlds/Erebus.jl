# Iron Core Formation and Metal Segregation

How does molten iron leave silicate rock to collect in a central core, and how does core formation alter the thermal evolution and volatile budget of a planetesimal?
Iron-nickel-sulfur alloy starts to melt near $1213\text{ K}$, below the silicate solidus near $1400\text{ K}$.
Dense metallic liquid first percolates downward through pores in solid rock.
Once silicate melting disrupts the crystalline matrix, metal settles as droplets.
This segregation releases gravitational energy as heat, and sinking metal and rising silicate exchange sensible heat.
It also carries hydrogen (H), carbon (C), nitrogen (N), and sulfur (S) toward the core and sets the core radius reported in output files.

---

## Physical Background and Motivation

Planetesimal differentiation separates metallic Fe-Ni-S liquids from silicate rock to form a central metallic core.
In the early solar system, short-lived radionuclides ($^{26}\text{Al}$ and $^{60}\text{Fe}$) heat planetesimal interiors ([Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)).

Fe-Ni-S alloy starts to melt near $T_{\text{eutectic}} \approx 1213\text{ K}$ (below the pure Fe-FeS eutectic near $1261\text{ K}$ due to Ni, P, and C), below the silicate solidus ($T_{\text{sol,sil}} \approx 1400\text{ K}$).
Progressive silicate melting then turns the rigid rock matrix into a convective magma ocean.

Dense molten metal moves through this environment in two regimes:
1. **Porous Darcy percolation**: Liquid metal trickles downward along silicate grain boundaries and pores.
2. **Stokes droplet settling**: Molten metal forms liquid droplets that sink through magma.

`Erebus.jl` couples both regimes in one drift-flux formulation during planetesimal melting.

---

## Metal Melting Thermodynamics

The metallic phase consists of an iron-nickel alloy with light elements, primarily sulfur.
Liquid metal formation is modeled as a partial melting process parameterized by the eutectic temperature $T_{\text{eutectic}}$ and a melting interval $\Delta T_{\text{metal}}$:

$$F_{\text{fe}}(T) = \begin{cases}
0, & T \le T_{\text{eutectic}} \\
\frac{T - T_{\text{eutectic}}}{\Delta T_{\text{metal}}}, & T_{\text{eutectic}} < T < T_{\text{eutectic}} + \Delta T_{\text{metal}} \\
1, & T \ge T_{\text{eutectic}} + \Delta T_{\text{metal}}
\end{cases}$$

For a marker with bulk metal volume fraction $X_{\text{fe,bulk}}$, the local molten metal volume fraction $\phi_m$ available for segregation transport is:

$$\phi_m = X_{\text{fe,bulk}} \cdot F_{\text{fe}}(T)$$

**Known limit.** After each segregation call, marker molten fraction resets to $X_{\text{fe,bulk}} \cdot F_{\text{fe}}(T)$ from local temperature without tracking refractory Fe enrichment in solid residue.
Repeated steps at constant sub-liquidus temperature therefore slowly drain residual metal toward $\phi_{\text{trap}} / F_{\text{fe}}(T)$, where $\phi_{\text{trap}}$ is the capillary trap floor (defined in Regime 1).

The local metallic phase density transitions from solid ($\rho_{\text{metal,solid}}$) to liquid ($\rho_{\text{metal,liquid}}$) over the melting interval:

$$\rho_{\text{metal}}(T) = (1 - F_{\text{fe}}) \rho_{\text{metal,solid}} + F_{\text{fe}} \rho_{\text{metal,liquid}}$$

### Liquid Metal Density Equations of State (`metal_density_mode`)

`metal_density_mode` selects the liquid metal density $\rho_{\text{metal,liquid}}$.
Both alloy laws define a reference density $\rho_0(w_S)$ at $T_0 = 1500\text{ K}$ from sulfur mass fraction $w_S \in [0, 0.40]$ (`sulfur_fraction`, default $0.31$):

1. `:sanloup2000` (default; [Sanloup et al., 2000](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)):
   $$\rho_0(w_S) = 7020.0 - 5050.0 \cdot w_S \quad [\text{kg/m}^3]$$
2. `:morard2014` ([Morard et al., 2014](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)):
   $$\rho_0(w_S) = 7020.0 \cdot (1.0 - 0.72 \cdot w_S) \quad [\text{kg/m}^3]$$
3. `:constant`: Fixed liquid density $\rho_{\text{metal}}$ (default $5450\text{ kg/m}^3$).

Both alloy laws apply the thermal-expansion and compression factor with $\alpha_m = 10^{-4}\text{ K}^{-1}$ and isothermal bulk modulus $K_T = 65\text{ GPa}$:

$$\rho_{\text{liquid}}(T, P) = \rho_0(w_S) \max\left(0.5,\ 1 - \alpha_m (T - T_0) + \frac{P}{K_T}\right)$$

Marker properties pass marker pressure $P$, whereas segregation cells evaluate $P = 0$.

Without the dry porosity model, marker density and thermal conductivity blend rock-plus-pore silicate matrix ($\rho_{\text{sil}}$, $k_{\text{sil}}$) and metal with $X_{\text{fe,bulk}}$:

$$\rho_{\text{eff}} = (1 - X_{\text{fe,bulk}}) \rho_{\text{sil}} + X_{\text{fe,bulk}} \rho_{\text{metal}}(T)$$

$$k_{\text{eff}} = (1 - X_{\text{fe,bulk}}) k_{\text{sil}} + X_{\text{fe,bulk}} k_{\text{metal}}$$

**Known limit.** This volume mean is the parallel upper bound: no arrangement of the 2 phases conducts heat better.
It exceeds the conductivity of isolated metal grains in solid silicate.

Within $T_{\text{eutectic}} \le T \le T_{\text{eutectic}} + \Delta T_{\text{metal}}$, metal heat capacity includes latent heat $L_{\text{metal}}$ weighted by $\rho_{\text{metal,solid}}$:

$$(\rho C_p)_{\text{eff,metal}} = (\rho C_p)_{\text{metal}} + \rho_{\text{metal,solid}} \frac{L_{\text{metal}}}{\Delta T_{\text{metal}}}$$

$$(\rho C_p)_{\text{eff}} = (1 - X_{\text{fe,bulk}}) (\rho C_p)_{\text{sil}} + X_{\text{fe,bulk}} (\rho C_p)_{\text{eff,metal}}$$

Solid and liquid metal share baseline $k_{\text{metal}}$ and $(\rho C_p)_{\text{metal}}$.

**Where this is checked.** Constant-density mixture properties and metal latent heat: [Core Formation validation](../validation/core_formation.md).
Alloy density models (`:sanloup2000`, `:morard2014`): [Core formation benchmark](../reference/benchmarks/core_formation.md).

### Marker properties with the dry porosity model

How do the pores of the dry porosity model change the silicate and metal mixture above?
With `porosity.model = "henke2012"`, the mixture above describes the pore-free grains, and the pores then scale it.
The fraction $X_{\text{fe,bulk}}$ is the metal fraction of the pore-free grain volume ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
The dry porosity $\phi_d$, without units, is the pore volume fraction of a marker.
The factor $1 - \phi_d$ multiplies the grain density, the grain heat capacity per volume and the radiogenic heating.
The pores lower the silicate and the metal conductivity separately, through the porous conductivity law $k_{por}(k, \phi_d)$ of [Henke et al. (2012)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering).

With core formation on, `porosity.T_sinter` and the initial rock temperatures `materials.tkm0[1:2]` must lie strictly below $T_{\text{eutectic}}$ so pressurized interior rock sinters before reaching $T_{\text{eutectic}}$.
Segregation moves metal only between markers with $\phi_d < 10^{-3}$ (`PHI_DRY_METAL_MOBILE`), whereas markers with $\phi_d \ge 10^{-3}$ keep their metal immobile ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation), Sect. 2.2).
The page [Porosity: cold pressing and hot sintering](porosity_sintering.md) gives the equations and a worked example.

**Known limit.** Under `henke2012` the planet radius $R_p$ stays fixed while the pores close.
The silicate mass and the metal mass of the body then rise in the same proportion.
The marker sum $\sum w_{3\text{D}} X_{\text{fe,bulk}}$ stays constant, where $w_{3\text{D}}$ is the marker weight of the segregation step: $2r$ in the spherical slice and 1 in the plane.

---

## Segregation Regimes

```
Solid Silicate Matrix                      Partially Molten Silicate                  Magma Ocean
(F_m < F_settle_start)                     (F_settle_start <= F_m <= F_perc_end)     (F_m > F_perc_end)
+------------------------+                 +------------------------+                 +------------------------+
| Darcy Percolation      |                 | Regime Transition      |                 | Stokes Droplet         |
| v_perc ~ k_fe / eta_fe |  ============>  | Cubic Hermite          |  ============>  | Settling               |
| Permeability power law |                 | Blending of v_seg      |                 | v_settle ~ d^2 Delta_rho|
+------------------------+                 +------------------------+                 +------------------------+
```

The segregation velocity magnitude $v_{\text{seg}}$ depends on the degree of silicate melting $F_m \in [0, 1]$.

### Regime 1: Porous Darcy Percolation ($F_m < F_{\text{settle\_start}}$)

In solid or low-melt silicate rock, molten iron moves by gravity-driven percolation through an interconnected network of pores and grain boundaries.

Because the interfacial energy between molten iron and solid silicates is high (dihedral wetting angle $\theta > 60^\circ$ at low pressures), metal melt forms isolated pockets until a critical percolation threshold $\phi_{\text{crit,perc}} \approx 0.05$ is exceeded.
Above this threshold, interconnected channels permit flow ([Yoshino et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).

The interstitial pore segregation velocity $v_{\text{perc}}$ for mobile metal transport follows Darcy's law:

$$v_{\text{perc}} = \frac{k_{\text{metal}}(\phi_m)}{\phi_m \, \eta_{\text{metal}}} \Delta\rho \, g$$

for $\phi_m > \max(\phi_{\text{crit,perc}}, \phi_{\text{trap}})$, where $\Delta\rho = \rho_{\text{metal}} - \rho_{\text{sil,eff}}(F_m)$ uses the melt-blended silicate density $\rho_{\text{sil,eff}} = (1 - F_m)\rho_{\text{sil,solid}} + F_m\rho_{\text{sil,melt}}$.

| Symbol | Description | Units |
|:---|:---|:---|
| $\Delta\rho$ | Density contrast: $\rho_{\text{metal}} - \rho_{\text{sil,eff}}$ | $\text{kg/m}^3$ |
| $\eta_{\text{metal}}$ | Dynamic viscosity of molten iron-sulfur alloy ($\sim 10^{-2}\text{ Pa}\cdot\text{s}$) | $\text{Pa}\cdot\text{s}$ |
| $g$ | Local gravitational acceleration directed radially inward | $\text{m/s}^2$ |
| $\phi_{\text{trap}}$ | Effective trapped metal threshold reduced smoothly from $\phi_{\text{residual}}$ to zero over $[F_{\text{settle\_start}}, F_{\text{perc\_end}}]$ | - |

The effective permeability for molten metal $k_{\text{metal}}(\phi_m)$ follows a modified Kozeny-Carman formulation:

$$k_{\text{metal}}(\phi_m) = \begin{cases}
0, & \phi_m \le \phi_{\text{crit,perc}} \\
k_{\text{ref}} \left(\frac{\phi_m - \phi_{\text{crit,perc}}}{\phi_0}\right)^n \left(\frac{1 - (\phi_m - \phi_{\text{crit,perc}})}{1 - \phi_0}\right)^{-2}, & \phi_{\text{crit,perc}} < \phi_m < \phi_{\text{pack}}
\end{cases}$$

where $\phi_{\text{crit,perc}}$ is the percolation threshold ($0.05$), $k_{\text{ref}}$ is the reference permeability ($10^{-9}\text{ m}^2$), $\phi_0$ is the reference porosity ($0.10$), and $n$ is the permeability exponent ($n = 3$).
`effective_metal_trap_fraction` lowers $\phi_{\text{trap}}$ smoothly from $\phi_{\text{residual}}$ to $0$ over $[F_{\text{settle\_start}}, F_{\text{perc\_end}}]$ via a cubic Hermite weight.
This reduction applies only when droplet settling is active.

### Regime 2: Stokes Droplet Settling ($F_m > F_{\text{perc\_end}}$)

Above $F_{\text{perc\_end}}$ (`[coreformation] F_perc_end`, default $0.50$), metal moves by droplet settling alone.
Silicate rheology uses a separate threshold, $\phi_{\text{crit}}$ (`[melting] phi_crit`, default $0.40$); it shares a default value with $F_{\text{settle\_start}}$ but configures matrix breakdown independently.

`compute_silicate_suspension_viscosity` evaluates exponential melt weakening $\eta_{\text{solid}} \exp(-\alpha_\eta F_m)$ below $\phi_{\text{crit}}$.
Over melt-fraction width `F_blend_width` ($0.10$) above $\phi_{\text{crit}}$, it blends in log space onto the crystal-suspension relation ([Roscoe, 1952](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Solomatov, 2015](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)):

$$\eta_{\text{susp}}(F_m) = \eta_{\text{melt}} \left(1 - \frac{1 - F_m}{1 - \phi_{\text{crit}}}\right)^{-2.5}$$

Here $\eta_{\text{solid}}$ is melt-free silicate viscosity [$\text{Pa}\cdot\text{s}$], $\alpha_\eta$ is the weakening exponent (`[melting] alpha_eta`), and $\eta_{\text{melt}}$ is silicate melt viscosity (`[melting] eta_melt`) [$\text{Pa}\cdot\text{s}$].
$\eta_{\text{susp}}$ clamps to $[\eta_{\min}, \eta_{\max}]$, with $\eta_{\min} = \min(0.01\text{ Pa}\cdot\text{s}, \eta_{\text{melt}})$ and `[solver] etamax`.
Settling uses this suspension viscosity rather than the matrix law in [Silicate melting](rock_melting.md) and `[solver] etamin`.

Terminal speed of an isolated droplet of radius $r_{\text{drop}}$ follows Stokes-Hadamard-Rybczynski flow:

$$v_{\text{stokes}} = \frac{2}{9} \frac{\Delta\rho \, g \, r_{\text{drop}}^2}{\eta_{\text{susp}}} \cdot C_{\text{HR}}$$

The factor $C_{\text{HR}} = (3 \eta_{\text{metal}} + 3 \eta_{\text{susp}}) / (2 \eta_{\text{susp}} + 3 \eta_{\text{metal}})$ activates only when `hadamard_rybczynski = true` (default `false` sets $C_{\text{HR}} = 1$).
The regime blend uses $v_{\text{settle}} = v_{\text{stokes}} \, h(\phi_m)$, where $h(\phi_m)$ is the hindered-settling factor defined below.

#### Droplet Size Determination

Droplet size depends on interfacial surface tension $\sigma$ (`sigma_metal_silicate` [N/m]) and critical Weber number $\text{We}_{\text{crit}}$ (`We_crit`) ([Stevenson, 1990](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Rubie et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Deguen et al., 2011](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Deguen et al., 2014](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)):

1. `:capillary_mean` (default): Gravity-capillary balance against Rayleigh-Taylor breakup:
   $$d_{\text{cap}} = \sqrt{\frac{\text{We}_{\text{crit}} \, \sigma}{\Delta\rho \, g}}$$
2. `:bond_mean`: Equivalent alias to `:capillary_mean`.
3. `:weber_mean`: Equivalent alias to `:capillary_mean`.
4. `:weber_turbulent`: Dynamic breakup from Stokes terminal speed estimate $v_{\text{est}}$ evaluated at `droplet_diameter_fixed / 2`:
   $$d_{\text{turb}} = \frac{\text{We}_{\text{crit}} \, \sigma}{\rho_{\text{sil,eff}} \, v_{\text{est}}^2}$$
5. `:fixed`: Constant prescribed droplet diameter $d_{\text{fixed}} = 2 r_{\text{drop}}$ (default $0.5\text{ cm} = 5.0\times 10^{-3}\text{ m}$).

#### Hindered Settling and Maximum Packing

At high metal volume fractions, droplet-droplet hydrodynamic interactions reduce the settling velocity.
This hindrance follows the [Richardson and Zaki (1954)](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology) power law:

$$h(\phi_m) = \left(1 - \frac{\phi_m}{\phi_{\text{pack}}}\right)^m$$

where $m$ is the hindrance exponent (default $4.5$), and $\phi_{\text{pack}}$ is maximum packing fraction (default $0.65$).
Settling flux $q_{\text{settle}}(\phi) = v_{\text{stokes},0} \, \phi \, (1 - \phi/\phi_{\text{pack}})^m$ [m/s] uses unhindered Stokes speed $v_{\text{stokes},0}$ and peaks at $\phi^* = \phi_{\text{pack}}/(m + 1)$.
Each active face evaluates the scalar Godunov flux on $[ \phi_R, \phi_D ]$ using donor mobility $v_{0,D}$ (unhindered donor Stokes speed) to avoid oscillations above $\phi^*$.

### Transition Regime ($F_{\text{settle\_start}} \le F_m \le F_{\text{perc\_end}}$)

Between the onset of droplet settling ($F_{\text{settle\_start}} = 0.40$) and complete matrix breakdown ($F_{\text{perc\_end}} = 0.50$), both processes occur concurrently as melt pockets coalesce into liquid pools.
`Erebus.jl` blends the two velocity limits using a $C^1$-continuous cubic Hermite polynomial weight $\xi(F_m)$ with normalized coordinate $s$:

$$s = \frac{F_m - F_{\text{settle\_start}}}{F_{\text{perc\_end}} - F_{\text{settle\_start}}}$$

$$\xi(F_m) = 3 s^2 - 2 s^3$$

$$v_{\text{seg}}(F_m) = (1 - \xi) \, v_{\text{perc}} + \xi \, v_{\text{settle}}$$

**Where this is checked.** [Core Formation validation](../validation/core_formation.md).

---

## Continuum Transport: Drift-Flux Formulation

Metal segregation is implemented as an explicit drift-flux transport step operating on top of the bulk hydrodynamic advection of the rock-fluid mixture.

The conservation of total metal mass is:

$$\frac{\partial \phi_m}{\partial t} + \nabla \cdot (\phi_m \mathbf{v}_{\text{matrix}}) + \nabla \cdot (\phi_m \mathbf{v}_{\text{seg}}) = 0$$

In the operator-split architecture of `Erebus.jl`:
1. Bulk advection by matrix flow $\nabla \cdot (\phi_m \mathbf{v}_{\text{matrix}})$ is handled by the marker Runge-Kutta advection scheme (`advect_markers!`).
2. Relative drift $\nabla \cdot (\phi_m \mathbf{v}_{\text{seg}})$ is solved on the Eulerian staggered grid by `apply_metal_segregation!`.

### Finite-Volume Discretization and Subcycling

Metal can cross several grid cells in one outer step, so the solver subcycles under the Courant-Friedrichs-Lewy factor CFL (`cfl_settling`, default $0.5$) using characteristic wave speed $v_{\text{char}} = \max(v_{\text{seg}}, |\partial q/\partial \phi_m|)$, where $q$ is metal flux [m/s]:

$$\Delta t_{\text{cfl}} = \text{CFL} \cdot \frac{\min(\Delta x, \Delta y)}{\max_{\text{active faces}} v_{\text{char}}}$$

Each substep takes $\Delta t_{\text{sub}} = \min(t_{\text{rem}}, \Delta t_{\text{cfl}})$, where $t_{\text{rem}}$ is remaining outer step time, so no substep exceeds $\Delta t_{\text{cfl}}$.

**Known limit.** If subcycling reaches `max_subcycles` (default `2000`) with $t_{\text{rem}} > 0$, it stops, logs a warning (`maxlog=10`), and freezes transport over $t_{\text{rem}}$.

!!! details "Subcycle operations in `apply_metal_segregation!`"
    1. Weight interior markers by $w_{3\text{D},m} = 2 r_m$ (`spherical_metric = true`) or $1$ (2D planar) to accumulate cell weight $W_{i,j}$, bulk metal $M_{\text{fe},i,j}$, and immutable solid metal $m_{\text{solid},i,j} = M_{\text{fe},i,j} - M_{\text{molten},i,j}$.
    2. Evaluate active-face rates along gravity from upwind percolation plus the Godunov settling flux.
    3. Limit donor outflows above $m_{\text{solid}} + \phi_{\text{trap}} W_{\text{donor}}$ (keeping liquid capillary floor $\phi_{\text{trap}}$ alongside solid metal) and cap receiver inflows at $\phi_{\text{pack}} W_{\text{recv}}$.
    4. Update cell metal and siderophile volatile inventories conservatively along realized metal fluxes, and advect silicate-hosted volatile and graphite inventories ($\text{H}_2\text{O}$, $\text{C}$, $\text{N}$, $\text{S}$, graphite) by equal-volume upward counterflow ($F_{\text{sil}} = -F_{\text{fe}}$) using donor silicate concentrations.
    5. Map negative cell metal changes onto molten markers proportionally to molten metal fraction $X_{\text{fem},m}$, positive metal changes proportionally to $\phi_{\text{pack}} - X_{\text{fe,bulk},m}$, and updated cell silicate volatile concentrations onto silicate markers via convex discrete-maximum-principle interpolation preserving sub-cell marker contrast and global extrema.
    6. Correct roundoff to conserve $\sum_m X_{\text{fe,bulk},m} w_{3\text{D},m}$ and total volatile element masses within $10^{-12}$.

**Where this is checked.** [Core Formation validation](../validation/core_formation.md) and [Core formation benchmark](../reference/benchmarks/core_formation.md).

---

## Energetics of Core Segregation

### Gravitational Dissipation

How much gravitational energy does core formation release?
Sinking metal releases gravitational energy as heat ([Monteux et al., 2009](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
Volumetric dissipation $Q_{\text{diss}}$ [$\text{W/m}^3$] uses realized face fluxes $J_{\text{realized}}$ [m/s], so immobilized metal in packed cores releases zero heat:

$$Q_{\text{diss}} = \Delta\rho \, g \, J_{\text{realized}}$$

The mean temperature rise from this heat scales as $R^2$.
It is about $0.01$ to $0.1\text{ K}$ at $R = 50\text{ km}$, and a rough estimate gives of order $10\text{ K}$ at $R = 500\text{ km}$, with larger local heating along descent paths.

### Counterflow Sensible Heat

How does counterflow move enthalpy between sinking metal and rising silicate?
At each active face $(D \to R)$, descending metal $\Delta V$ at donor substep temperature $T^*_D$ [K] replaces equal silicate rising at receiver substep temperature $T^*_R$ [K], shifting sensible enthalpy by:

$$\Delta E_{D \to R} = \left[(\rho C_p)_m T^*_D - (\rho C_p)_s T^*_R\right] \Delta V$$

Each substep updates enthalpy $E_i = C_i T^*_i$ and recovers $T^*_i$ from updated sensible capacity $C_i$ [$\text{J/(m}^3\text{ K)}$].
After subcycling, $w_{c,i}/w_{\text{full},i}$ normalizes step heat using initial capacity $C_i^{\text{init}}$ and temperature $T_i^{\text{init}}$, where $w_{c,i}$ is active rock weight and $w_{\text{full},i}$ is expected full-cell weight:

$$Q_{\text{sens}, i} = \frac{w_{c,i}}{w_{\text{full},i}} C_i^{\text{init}} \frac{T^*_i - T_i^{\text{init}}}{\Delta t}$$

The thermal solver applies the combined source $Q_{\text{seg}} = Q_{\text{diss}} + Q_{\text{sens}}$:

$$\rho C_p \frac{DT}{dt} = \nabla \cdot (K \nabla T) + H_{\text{radio}} + Q_{\text{seg}} + Q_{\text{shear}}$$

**Known limit.** Counterflow conserves bare sensible enthalpy using $(\rho C_p)_m$ and $(\rho C_p)_s$, excluding metal and silicate latent heat across faces with differing melt fractions.

**Where this is checked.** [Core Formation validation](../validation/core_formation.md).

---

## Metal-Silicate Volatile Partitioning

How do volatile elements split between sinking iron metal and molten silicate rock during core formation?
Siderophile and chalcophile volatiles dissolve into liquid iron alloy according to equilibrium partition laws that depend on temperature, pressure, redox state, and alloy composition.

The Nernst partition coefficient $D_i^{\text{met/sil}}$ [-] relates the mass concentration of element $i$ in molten metal $C_i^{\text{metal}}$ [ppmw] to its concentration in coexisting silicate melt $C_i^{\text{silicate}}$ [ppmw]:

$$D_i^{\text{met/sil}} = \frac{C_i^{\text{metal}}}{C_i^{\text{silicate}}}$$

### Empirical Parameterizations

Which experimental laws set $D_i^{\text{met/sil}}$ for carbon, nitrogen, hydrogen, and sulfur?
`Erebus.jl` evaluates calibrated regressions in temperature $T$ [K], pressure $P$ [GPa], oxygen fugacity $\Delta\text{IW}$ [log10 units relative to Iron-Wustite], silicate melt polymerization $\text{NBO/T}$ [-], melt water $w_{\text{H}_2\text{O}}$ [wt%], and closed alloy mass and mole fractions $w_j, x_j$ [-]:

1. **Carbon (`model_carbon`)**:
   - `:li2016` (default; [Li et al., 2016](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2019a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) blends an oxidized carbonate branch $\log_{10} D_{\text{C,ox}}$ with a reduced hydrous branch $\log_{10} D_{\text{C,red}}$ and adds alloy sulfur suppression $\Delta_{\text{S}}$:

$$\log_{10} D_{\text{C,ox}} = \frac{2920}{T} + \frac{115 P}{T} - 0.66 \, \text{NBO/T} - 0.15 \, \Delta\text{IW} - 0.17 \, X_{\text{H}_2\text{O}} - 2.9 \, x_{\text{Ni}} + 2.26$$

$$\log_{10} D_{\text{C,red}} = 0.19 \, \Delta\text{IW} - \Phi(X_{\text{H}_2\text{O}}) - 2.6 \, x_{\text{Si}} + 4.0, \quad \Delta_{\text{S}} = -\frac{0.0050}{\ln 10} (100 \, w_{\text{S}})^2$$

$$\log_{10} D_{\text{C}} = -\frac{1}{4} \log_{10}\!\left(10^{-4 \log_{10} D_{\text{C,ox}}} + 10^{-4 \log_{10} D_{\text{C,red}}}\right) + \Delta_{\text{S}}$$

   Here $X_{\text{H}_2\text{O}}$ [-] is molar melt water fraction, and $\Phi(X_{\text{H}_2\text{O}}) = 26.9 \, X_{\text{H}_2\text{O}}$ for $X_{\text{H}_2\text{O}} \le 0.050$ with a $C^1$ logarithmic continuation above $0.050$.
   - Alternatives `:chi2014` ([Chi et al., 2014](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Campbell et al., 2009](../reference/bibliography.md#Thermodynamics-Redox-Buffers-and-Gas-Speciation)), `:blanchard2022` ([Blanchard et al., 2022](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), `:constant` (`D_C_const`), and `non_henrian_carbon` scaling ([Grewal et al., 2021b](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) are detailed in [Core Geochemistry](../reference/benchmarks/core_geochemistry.md).

2. **Nitrogen (`model_nitrogen`)**:
   - `:shi2022` (default; [Shi et al., 2022](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) captures reduced silicate nitride ($\text{N}^{3-}$) stabilization and alloy light-element expulsion:

$$\log_{10} D_{\text{N}} = -0.38 + \frac{3370}{T} + \frac{75 P}{T} + 0.56 \, \text{NBO/T} + 0.47 \, \Delta\text{IW} + 1.97 \log_{10}(1 - x_{\text{S}}) + 5.73 \log_{10}(1 - x_{\text{C}}) + 3.88 \log_{10}(1 - x_{\text{Ni}}) + 5.52 \log_{10}(1 - x_{\text{Si}})$$

   - Alternatives `:grewal2021` ([Grewal et al., 2021a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), `:grewal2019b` ([Grewal et al., 2019b](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), and `:constant` (`D_N_const`) are selectable.

3. **Hydrogen (`model_hydrogen`)**:
   - `:tagawa2021` (default; [Tagawa et al., 2021](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Dasgupta et al., 2024](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) converts molar to mass partitioning with $M_{\text{sil}} = 0.060\text{ kg mol}^{-1}$ and alloy molar mass $M_{\text{alloy}}$ [$\text{kg mol}^{-1}$] ($1\text{ wt}\% \text{ H}_2\text{O} \approx 1118.98\text{ ppmw H}$):

$$\log_{10} D_{\text{H}} = 0.692 - \frac{4590}{T} + \frac{141 P}{T} - 0.25 \, \Delta\text{IW} + \log_{10}\!\left(\frac{M_{\text{sil}}}{M_{\text{alloy}}}\right)$$

   - Alternatives `:malavergne2019` ([Malavergne et al., 2019](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), `:clesi2018` ([Clesi et al., 2018](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), and `:constant` (`D_H_const`) are selectable.

4. **Sulfur (`model_sulfur`)**:
   - `:boujibar2014` (default; [Boujibar et al., 2014](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) uses silicate $\text{FeO}$ mass percentage $X_{\text{FeO,wt}\%}$, sulfide capacity $\log_{10} C_{\text{S}} = -5.498 + 3.15 \, X_{\text{FeO,mol}}$, and $l_{\text{Si}} = \log_{10}(1 - w_{\text{Si}})$:

$$\log_{10} D_{\text{S}} = \frac{405}{T} + \frac{136 P}{T} + \log_{10} X_{\text{FeO,wt}\%} - \log_{10} C_{\text{S}} + 32 l_{\text{Si}} + 181 l_{\text{Si}}^2 + 305 l_{\text{Si}}^3 + 30.2 \log_{10}(1 - w_{\text{C}}) + 1.13 \log_{10}(1 - w_{\text{Fe}}) + 10.7 \log_{10}(1 - w_{\text{Ni}}) - 3.72$$

   - Alternatives `:suer2017` ([Suer et al., 2017](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) and `:constant` (`D_S_const`) are selectable.

The table evaluates default anhydrous coefficients at $T = 1800\text{ K}$, $P = 0.1\text{ GPa}$, $\text{NBO/T} = 2.2$, $w_{\text{Ni}} = 0.05$, and $w_{\text{C}} = 0.005$.
At $w_{\text{S}} = 0.31$, sulfur lowers $D_{\text{C}}$ by a factor of $115$ and $D_{\text{N}}$ by a factor of $2.9$, inverting $D_{\text{C}} / D_{\text{N}}$ below unity.

| Element | $w_{\text{S}}$ | $D_i$ at $\Delta\text{IW} = 0$ | $D_i$ at $\Delta\text{IW} = -2$ |
|:---|:---|:---|:---|
| C (`:li2016`) | $0$ | $200$ | $399$ |
| C (`:li2016`) | $0.31$ | $1.73$ | $3.46$ |
| N (`:shi2022`) | $0$ | $389$ | $44.7$ |
| N (`:shi2022`) | $0.31$ | $135$ | $15.5$ |
| H (`:tagawa2021`) | $0$ | $0.0154$ | $0.0487$ |
| H (`:tagawa2021`) | $0.31$ | $0.0189$ | $0.0598$ |
| S (`:boujibar2014`) | $0$ | $3.63$ | $8.98$ |
| S (`:boujibar2014`) | $0.31$ | $52.8$ | $51.4$ |

**Where this is checked.** [Core geochemistry benchmark](../reference/benchmarks/core_geochemistry.md).

### Dynamic Alloy Saturation Ceilings and Elemental Mass Conservation

How does the solver enforce alloy solubility limits while conserving volatile mass on every marker?
When molten metal ($F_{\text{fe}} > 0$) coexists with silicate melt ($F_m > 0$), `equilibrate_metal_silicate_volatiles!` solves a coupled fixed-point step across $\text{S}$, $\text{C}$, $\text{N}$, and $\text{H}$ so that $D_i$ and alloy saturation caps reflect the self-consistent alloy sulfur and carbon contents.

With `dynamic_saturation_caps = true` (default), alloy graphite saturation $C_{\text{C,sat}}$ [ppmw] follows [Tsuno et al. (2018)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) and alloy nitrogen solubility $C_{\text{N,sat}}$ [ppmw] follows [Speelmanns et al. (2018)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) with high-sulfur suppression ([Grewal et al., 2019a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)):

$$\ln(C_{\text{C,sat,wt}\%}) = -33.59 - \frac{2726}{T} - \frac{38.7 P}{T} + 7.51 \ln\!\big(100(1 - w_{\text{S}})\big) + 0.48 \ln\!\big(100(1 - w_{\text{Ni}})\big) + 5.5 \ln(1 - w_{\text{Si}})$$

$$C_{\text{N,sat,wt}\%} = \left(1.23 \, P^{0.88} + \exp\!\left[\frac{1120}{T - 273.15} - 2.2\right]\right)(1 - w_{\text{S}})^{1.5}$$

Here $P$ is in GPa and $1\text{ wt}\% = 10^{4}\text{ ppmw}$, while sulfur and hydrogen alloy ceilings stay at $3.65 \times 10^{5}\text{ ppmw}$ and $1.0 \times 10^{4}\text{ ppmw}$.
Setting `dynamic_saturation_caps = false` restores fixed alloy ceilings of $7.0 \times 10^{4}\text{ ppmw}$ for carbon and $4.0 \times 10^{4}\text{ ppmw}$ for nitrogen.

Total volatile mass $M_{i,\text{total}}$ on a marker sums over silicate mass share $m_{\text{sil}} = (1 - X_{\text{fe,bulk}}) \rho_{\text{sil}}$ and metal mass share $m_{\text{met}} = X_{\text{fe,bulk}} \rho_{\text{met}}$:

$$M_{i,\text{total}} = m_{\text{sil}} C_{i,\text{sil}} + m_{\text{met}} C_{i,\text{met}}$$

In the unconstrained Nernst regime, the equilibrium silicate melt concentration $C_{i,\text{sil\_melt}}^{\text{eq}}$ is:

$$C_{i,\text{sil\_melt}}^{\text{eq}} = \frac{M_{i,\text{total}}}{m_{\text{sil}} F_{\text{melt,eff}} + D_i m_{\text{met}}}$$

Here $F_{\text{melt,eff}} = \max(F_m, 10^{-4})$ prevents division by zero at incipient melting, and equilibrium phase concentrations follow $C_{i,\text{sil}}^{\text{eq}} = F_m C_{i,\text{sil\_melt}}^{\text{eq}}$ and $C_{i,\text{met}}^{\text{eq}} = D_i C_{i,\text{sil\_melt}}^{\text{eq}}$ up to the phase saturation caps.
Kinetic exchange advances metal concentration with rate fraction $\alpha_{\text{eq}} \in [0, 1]$ (`equilibration_rate`) and mirrors the mass change into the silicate phase:

$$\Delta C_{i,\text{met}} = \alpha_{\text{eq}} \left(C_{i,\text{met}}^{\text{eq}} - C_{i,\text{met}}\right), \quad \Delta C_{i,\text{sil}} = -\Delta C_{i,\text{met}} \left(\frac{m_{\text{met}}}{m_{\text{sil}}}\right)$$

This mirrored update conserves elemental volatile mass to machine precision on every marker.

**Where this is checked.** [Core geochemistry benchmark](../reference/benchmarks/core_geochemistry.md) and [Volatile Transport, Partitioning, Degassing, and Escape](../validation/volatile_transport.md).

---

## Advective Core Segregation Transport of Volatiles

As molten metallic droplets sink under gravity, dissolved volatiles move with the metallic flux.
Within `apply_metal_segregation!`, volatile flux $F_k$ at each active cell face uses donor-cell metal volatile concentration $M_{\text{fe},k}/M_{\text{fe}}$ [ppmw]:

$$F_k = F_{\text{fe}} \cdot \left(\frac{M_{\text{fe}, k}}{M_{\text{fe}}}\right)_{\text{donor}}$$

where $F_{\text{fe}}$ is the realized metal flux, $k \in \{\text{H}, \text{C}, \text{N}, \text{S}\}$, and flux sign selects the donor cell.
Cell inventories update over west, east, north, and south faces ($F_{w,k}, F_{e,k}, F_{n,k}, F_{s,k}$) during each substep $\Delta t_{\text{sub}}$:

$$M_{\text{fe}, k}^{n+1} = M_{\text{fe}, k}^n + \Delta t_{\text{sub}} \left(F_{w, k} - F_{e, k} + F_{n, k} - F_{s, k}\right)$$

### Dynamic Sulfur Density Feedback

With `dynamic_sulfur_density = true`, each marker and cell computes alloy sulfur content $w_S = X_{\text{fe},S} \cdot 10^{-6}$ from metal sulfur concentration $X_{\text{fe},S}$ [ppmw], clamped to $[0, 0.40]$.
The local $w_S$ enters the selected `metal_density_mode` alloy law to set $\Delta\rho = \rho_{\text{metal}}(w_S) - \rho_{\text{sil,eff}}(F_m)$; under `:constant`, alloy density stays fixed.
Sulfur-poor metal is denser and segregates faster, whereas sulfur-rich metal sinks more slowly.

### Integrated Core Volatile Budgets and Core Radius

`compute_core_volatile_budgets` integrates over core markers whose bulk metal fraction reaches $\phi_{\text{cut}}$ (`[metal_partition] phi_core_threshold`, default $0.40$).
Each marker $m$ carries 3D volume $V_m = A_m (2 r_m)$, where $A_m$ is its 2D cell share [$\text{m}^2$] and $r_m$ is radial distance from center [m]:

$$M_{\text{core}, k} = \sum_{X_{\text{fe,bulk}, m} \ge \phi_{\text{cut}}} X_{\text{fe,bulk}, m} \, \rho_{\text{metal}} \, V_m \, \left(X_{\text{fe}, k, m} \cdot 10^{-6}\right)$$

$$M_{\text{core}, \text{metal}} = \sum_{X_{\text{fe,bulk}, m} \ge \phi_{\text{cut}}} X_{\text{fe,bulk}, m} \, \rho_{\text{metal}} \, V_m$$

Mean core volatile mass fractions $w_{\text{core}, k} = M_{\text{core}, k} / M_{\text{core}, \text{metal}}$ allow comparison with magmatic iron meteorites (groups IIAB, IIIAB, IVA, IVB).

When core segregation or partitioning is active, `state.accumulators.rcore` stores $(3 V_{\text{core}} / 4\pi)^{1/3}$ from core marker volume $V_{\text{core}}$.
This update runs on telemetry, snapshot, and active hydrothermal steps.
Hydrothermal convection uses `rcore` as the inner core boundary to suppress porous water flow inside segregated metal cores ($r_m \le r_{\text{core}}$).
Separately, `compute_core_radius` converts a compact metallic mass $M_{\text{core,metal}}$ at density $\rho_{\text{metal}}$ and $\phi_{\text{pack}}$ to an equivalent radius; the time loop does not call this helper.

**Where this is checked.** [Volatile Transport, Partitioning, Degassing, and Escape](../validation/volatile_transport.md) checks coupled metal-silicate partitioning and core volatile sequestration.

---

## Normative Accessory Mineral Tracking and Meteorite Diagnostics

While the binary Fe-FeS eutectic is ~1261 K at low pressure, minor nickel, phosphorus, and carbon depress initial melting to ~1213 K (940 °C; [Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Chabot and Drake, 1999](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).
Below this temperature ($T \le T_{\text{eutectic}}$), minor and volatile elements in solid metallic iron exsolve into accessory phases:
1. Troilite ($\text{FeS}$): Formed from sulfur via molar conversion $w_{\text{troilite}} = w_S \cdot (M_{\text{FeS}} / M_S) \approx 2.742 \cdot w_S$.
2. Schreibersite ($(\text{Fe,Ni})_3\text{P}$): Formed from phosphorus with nickel molar fraction $x_{\text{Ni}} = 0.25$, yielding $w_{\text{schreibersite}} \approx 6.478 \cdot w_P$.
3. Cohenite ($(\text{Fe,Ni})_3\text{C}$) and graphite ($\text{C}$): Formed from carbon up to the carbide saturation limit ($w_{C,\text{max}} \approx 0.0667$). Excess carbon precipitates as elemental graphite.
4. Nitrides ($\text{Fe}_4\text{N}$, $\text{CrN}$, or $\text{TiN}$): Formed from nitrogen according to the selected mode.
5. Metal matrix: Residual solid metallic alloy.

### Thermal Dissolution

During heating through the eutectic interval ($T_{\text{eutectic}} \le T \le T_{\text{eutectic}} + \Delta T_{\text{transition}}$), solid accessory phases dissolve into metallic liquid:

$$X_{m, i} = F_{\text{solid}}(T) \cdot w_i^{\text{stoich}}$$

where $F_{\text{solid}}(T) = 1.0 - (T - T_{\text{eutectic}}) / \Delta T_{\text{transition}}$.

### Regional Classification

Marker phase distributions are integrated over core, mantle, and crust domains.
`Erebus.jl` assigns meteorite affinity classes following [Benedix et al. (1998)](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology) and [Benedix et al. (2000)](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology) using internal numerical model thresholds:
- Magmatic differentiated bodies ($f_{\text{molten,core}} \ge 0.80$, $f_{\text{metal,core}} \ge 0.40$, and $f_{\text{solid,crust}} \le 0.005$): Corresponds to groups IIIAB, IVA, and IVB.
- Primitive incomplete bodies ($f_{\text{molten,core}} \le 0.60$ and $f_{\text{solid,crust}} \ge 0.01$): Corresponds to IAB complexes and winonaites.
- Transitional bodies: Intermediate segregation states.

---

## Source Code Architecture

| Physical Component | Source File | Key Functions |
|:---|:---|:---|
| Parameter definition | `src/config.jl` | `CoreFormationConfig`, `MetalPartitionConfig`, `PhaseTrackingConfig` |
| Partition coefficients and alloy saturation | `src/physics/metal_partitioning.jl` | `compute_metal_silicate_partition_coefficient`, `compute_metal_silicate_partition_coefficients`, `compute_alloy_carbon_saturation_ppmw`, `compute_alloy_nitrogen_saturation_ppmw` |
| Volatile equilibration | `src/physics/metal_partitioning.jl` | `equilibrate_metal_silicate_volatiles!` |
| Accessory minerals | `src/physics/normative_minerals.jl` | `compute_troilite_stoichiometry`, `compute_schreibersite_stoichiometry`, `compute_cohenite_graphite_stoichiometry`, `compute_nitride_stoichiometry`, `compute_normative_mineral_assemblage` |
| Regional modes | `src/physics/normative_minerals.jl` | `compute_regional_mineral_modes` |
| Core budget integration | `src/physics/metal_partitioning.jl` | `compute_core_volatile_budgets` |
| Melt fraction, rheology, and velocity | `src/physics/core_dynamics.jl` | `compute_metal_melt_fraction`, `compute_silicate_suspension_viscosity`, `effective_metal_trap_fraction`, `metal_segregation_velocity`, `segregation_dissipation_heating`, `compute_core_radius` |
| Marker tracking and properties | `src/particles.jl` | `compute_marker_properties!`, `setup_marker_metal_properties`, `setup_marker_metal_volatile_properties`, `setup_marker_phase_tracking_properties`, `replenish_markers!` |
| Conservative transport | `src/numerics/segregation.jl`, `src/numerics/thermal.jl` | `apply_metal_segregation!`, `assemble_thermal_lse!` |
| Main simulation integration | `src/simulation/loop.jl` | Timestep loop sequence and checkpoint persistence |

For parameter defaults and bounds, see the [Configuration Schema Reference](../reference/config_schema.md#coreformation).
For full citations and DOIs, see the [Bibliography and Citations](../reference/bibliography.md).
