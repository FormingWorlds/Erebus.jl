# Iron Core Formation and Metal Segregation

How does molten iron separate from silicate rock into a central core, and how does core formation reshape the thermal budget, volatile inventory, and meteorite mineralogy of a planetesimal?
While the binary Fe-FeS eutectic sits near $1261\;\text{K}$, minor nickel, phosphorus, and carbon lower alloy melting onset to $\approx 1213\;\text{K}$ ($940\;^\circ\text{C}$), below the $1400\;\text{K}$ silicate solidus.
Liquid alloy drains first by porous Darcy percolation once connected melt passes a capillary threshold ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)), and then settles as hindered Stokes droplets once silicate melting breaks up the rock matrix ([Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)).
Sinking metal releases gravitational energy, exchanges counterflow sensible heat and siderophile volatiles (H, C, N, S) with silicate melt, and sets the segregated core radius $R_\mathrm{core}$.

---

## Metal Melting Thermodynamics

How does `Erebus.jl` compute molten metal fraction, alloy density, and bulk marker thermal properties?
The short answer: alloy melt fraction ramps linearly over $[T_\mathrm{eutectic}, T_\mathrm{eutectic} + \Delta T_\mathrm{metal}]$, liquid density depends on dissolved sulfur and temperature via selectable alloy equations of state, and metal latent heat enters marker heat capacity over the eutectic window.

From eutectic onset $T_\mathrm{eutectic}$ (`coreformation.T_eutectic`, default $1213.0\;\text{K}$) and width $\Delta T_\mathrm{metal}$ (`coreformation.dT_metal`, default $50.0\;\text{K}$), metal melt fraction $F_\mathrm{fe}(T)$ and mobile molten metal volume fraction $\phi_m$ on a marker with bulk metal fraction $X_\mathrm{fe,bulk}$ are:

$$F_\mathrm{fe}(T) = \mathrm{clamp}\!\left(\frac{T - T_\mathrm{eutectic}}{\Delta T_\mathrm{metal}},\,0,\,1\right), \qquad \phi_m = X_\mathrm{fe,bulk}\,F_\mathrm{fe}(T)$$

**Known limit.** Re-evaluating $\phi_m = X_\mathrm{fe,bulk}F_\mathrm{fe}(T)$ from temperature after each step without tracking refractory solid-Fe enrichment lets sustained constant sub-liquidus temperatures drain residual metal down toward $\phi_\mathrm{trap}/F_\mathrm{fe}(T)$.

### Liquid Metal Density Equations of State (`metal_density_mode`)

How do dissolved sulfur, temperature, and pressure set liquid iron-alloy density?
The short answer: `coreformation.metal_density_mode` selects between two laboratory Fe-FeS reference laws at $T_0 = 1500\;\text{K}$ (`:sanloup2000` default, or `:morard2014`) scaled by thermal expansion and isothermal compression, or a `:constant` density (`5450 kg/m^3`).

For alloy sulfur mass fraction $w_S \in [0, 0.40]$ (`coreformation.sulfur_fraction`, default $0.31$), reference liquid density $\rho_0(w_S)$ in $\text{kg/m}^3$ is ([Sanloup et al., 2000](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Morard et al., 2014](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)):
- `:sanloup2000` (default): $\rho_0(w_S) = 7020.0 - 5050.0\,w_S$.
- `:morard2014`: $\rho_0(w_S) = 7020.0\,(1.0 - 0.72\,w_S)$.
- `:constant`: fixed $\rho_\mathrm{metal}$ (`coreformation.rho_metal`, default $5450.0\;\text{kg/m}^3$).

With $\alpha_m = 10^{-4}\;\text{K}^{-1}$ and $K_T = 65\;\text{GPa}$, alloy density is $\rho_\mathrm{liquid}(T, P) = \rho_0(w_S)\max(0.5, 1 - \alpha_m(T - T_0) + P/K_T)$ (marker properties pass marker pressure $P$, whereas segregation cells evaluate $P = 0$), blended with solid metal density $\rho_\mathrm{metal,solid}$ (`5700 kg/m^3`) via $\rho_\mathrm{metal}(T) = (1 - F_\mathrm{fe})\rho_\mathrm{metal,solid} + F_\mathrm{fe}\rho_\mathrm{liquid}$.
Without `:henke2012`, marker density, conductivity (parallel volume-mean upper bound, exceeding isolated-grain effective-medium conductivity), and apparent heat capacity (adding $\rho_\mathrm{metal,solid}L_\mathrm{metal}/\Delta T_\mathrm{metal}$ inside the eutectic window, with `coreformation.L_metal` $= 2.7\times 10^5\;\text{J/kg}$) weight silicate and metal by $X_\mathrm{fe,bulk}$.

**Where this is checked.** [Core Formation](../validation/core_formation.md) and `test/test_core_formation.jl`.

### Marker Properties with the Dry Porosity Model

How do the pores of `porosity.model = :henke2012` modify the silicate-metal mixture and percolation rules?
The short answer: under `:henke2012`, $X_\mathrm{fe,bulk}$ represents the metal share of pore-free solid grains, dry porosity $\phi_d$ scales grain density, heat capacity, and radiogenic power by $(1 - \phi_d)$ while lowering conductivities via Henke's porous law, and metal moves only between sintered markers with $\phi_d < 10^{-3}$ ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)).

Configuration validation requires `porosity.T_sinter < coreformation.T_eutectic` and `materials.tkm0[1:2] < coreformation.T_eutectic` (`ArgumentError` otherwise) so interior pores sinter closed before iron melts, holding metal immobile on unsintered outer markers with $\phi_d \ge 10^{-3}$ (`PHI_DRY_METAL_MOBILE`; see [Porosity: Cold Pressing & Hot Sintering](porosity_sintering.md)).
**Known limit.** Because outer radius $R_p$ remains fixed while `:henke2012` pores close, total grain mass rises proportionally while conserving $\sum_m w_{\mathrm{3D},m} X_{\mathrm{fe,bulk},m}$.

**Where this is checked.** [Core Formation](../validation/core_formation.md) and `test/test_porosity_henke.jl`.

---

## Segregation Regimes

### Porous Darcy Percolation in Solid Silicate

How does liquid iron drain through solid silicate rock despite high interfacial surface energy?
The short answer: high dihedral wetting angles ($\theta > 60^\circ$) trap molten iron in isolated pockets until molten metal fraction $\phi_m$ exceeds a percolation connectivity threshold $\phi_\mathrm{crit,perc} = 0.05$, above which modified Kozeny-Carman Darcy percolation drains metal inward ([Yoshino et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).

Note that `[coreformation]` orders its transition bounds opposite to `[magma_transport]`: `validate_config` enforces $F_\mathrm{settle\_start} \le F_\mathrm{perc\_end}$ (`0.40 <= 0.50`, throwing `ArgumentError` otherwise), so percolation acts for $F_m < F_\mathrm{perc\_end}$ and droplet settling acts for $F_m \ge F_\mathrm{settle\_start}$ (both active on $[0.40, 0.50]$).
For $\phi_m > \max(\phi_\mathrm{crit,perc}, \phi_\mathrm{trap})$ with density contrast $\Delta\rho = \rho_\mathrm{metal} - [(1 - F_m)\rho_\mathrm{sil,solid} + F_m\rho_\mathrm{sil,melt}]$ and liquid-metal viscosity $\eta_\mathrm{metal}$ (`1e-2 Pa s`), interstitial percolation speed $v_\mathrm{perc}$ in $\text{m/s}$ and metal permeability $k_\mathrm{metal}(\phi_m)$ in $\text{m}^2$ (`k_metal_ref = 1e-9 m^2`, `phi0 = 0.10`, $n = 3$) are:

$$v_\mathrm{perc} = \frac{k_\mathrm{metal}(\phi_m)}{\phi_m\eta_\mathrm{metal}}\Delta\rho\,g, \qquad k_\mathrm{metal}(\phi_m) = k_\mathrm{ref}\left(\frac{\phi_m - \phi_\mathrm{crit,perc}}{\phi_0}\right)^n\left(\frac{1 - (\phi_m - \phi_\mathrm{crit,perc})}{1 - \phi_0}\right)^{-2}$$

Below $\phi_\mathrm{crit,perc}$, $k_\mathrm{metal} = 0$.
When `settling_active = true`, `effective_metal_trap_fraction` lowers capillary residual trap $\phi_\mathrm{trap}$ smoothly from `coreformation.phi_residual` (`0.02`) to $0$ over $[F_\mathrm{settle\_start}, F_\mathrm{perc\_end}]$.

**Where this is checked.** [Core Formation](../validation/core_formation.md) and `test/test_core_formation.jl`.

### Stokes Droplet Settling and Smoothstep Transition

How fast do iron droplets settle through a disaggregated magma ocean, and how do the two regimes join?
The short answer: above `melting.phi_crit` (`0.40`, configured independently of `coreformation.F_settle_start`), silicate suspension viscosity follows the Roscoe crystal-suspension curve, clamped between a separate suspension floor and `solver.etamax`.
Capillary-Weber breakup sets droplet diameter, Richardson-Zaki hindrance slows dense swarms toward packing $\phi_\mathrm{pack} = 0.65$, and a $C^1$ Hermite weight blends percolation into settling over $F_m \in [F_\mathrm{settle\_start}, F_\mathrm{perc\_end}] = [0.40, 0.50]$.

Unlike the Stokes-Darcy matrix floor (`solver.etamin = 1e12 Pa s`), `compute_silicate_suspension_viscosity` evaluates $\eta_s\exp(-\alpha_\eta F_m)$ for $F_m \le \phi_\mathrm{crit}$ and Hermite-blends over $[\phi_\mathrm{crit}, \phi_\mathrm{crit} + 0.10]$ onto $\min(\eta_\mathrm{roscoe}, \eta_s e^{-\alpha_\eta\phi_\mathrm{crit}})$, clamped between $\min(0.01\;\text{Pa}\cdot\text{s}, \eta_\mathrm{melt})$ and `solver.etamax` ($10^{23}\;\text{Pa}\cdot\text{s}$) ([Roscoe, 1952](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Solomatov, 2015](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)):

$$\eta_\mathrm{roscoe}(F_m) = \eta_\mathrm{melt}\max\!\left(1 - \frac{1 - F_m}{1 - \phi_\mathrm{crit}},\,10^{-12}\right)^{-2.5}, \qquad v_\mathrm{stokes} = \frac{2}{9}\frac{\Delta\rho\,g\,r_\mathrm{drop}^2}{\eta_\mathrm{susp}}C_\mathrm{HR}$$

Here $C_\mathrm{HR} = (3\eta_\mathrm{metal} + 3\eta_\mathrm{susp})/(2\eta_\mathrm{susp} + 3\eta_\mathrm{metal})$ applies when `coreformation.hadamard_rybczynski = true`; the default `false` sets $C_\mathrm{HR} = 1$.
Droplet diameter $2r_\mathrm{drop}$ (clamped to `[2e-4, 0.1] m` via `droplet_radius_min`/`droplet_radius_max`) is selected by `coreformation.droplet_size_mode` ([Stevenson, 1990](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Rubie et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Deguen et al., 2011](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Deguen et al., 2014](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)):
- `:capillary_mean` (default, aliases `:bond_mean`, `:weber_mean`). $\sqrt{\mathrm{We}_\mathrm{crit}\sigma/(\Delta\rho\,g)}$ with `We_crit = 10` and `sigma_metal_silicate = 1.0 N/m`.
- `:weber_turbulent`. $\mathrm{We}_\mathrm{crit}\sigma/(\rho_\mathrm{sil,eff}v_\mathrm{est}^2)$, evaluating terminal speed $v_\mathrm{est}$ at `droplet_diameter_fixed / 2`.
- `:fixed`. `coreformation.droplet_diameter_fixed` (`5e-3 m`).

With hindrance factor $h(\phi_m) = (1 - \phi_m/\phi_\mathrm{pack})^m$ ($m = 4.5$, $\phi_\mathrm{pack} = 0.65$; [Richardson and Zaki, 1954](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)), hindered speed $v_\mathrm{settle} = v_\mathrm{stokes}\,h(\phi_m)$ blends via $v_\mathrm{seg}(F_m) = (1 - \xi)v_\mathrm{perc} + \xi v_\mathrm{settle}$ with $\xi = 3s^2 - 2s^3$ and $s = \mathrm{clamp}((F_m - F_\mathrm{settle\_start})/(F_\mathrm{perc\_end} - F_\mathrm{settle\_start}), 0, 1)$.

**Where this is checked.** [Core Formation](../validation/core_formation.md) and `test/test_core_formation.jl`.

---

## Drift-Flux Subcycling and Energetics

### Finite-Volume Godunov Subcycling

How does `apply_metal_segregation!` transport molten metal without numerical oscillations above the hindered-flux peak $\phi^* = \phi_\mathrm{pack}/(m + 1)$?
The short answer: operator-split finite-volume subcycling evaluates donor-mobility scalar Godunov settling fluxes on active faces under a Courant-Friedrichs-Lewy (CFL) wave-speed bound, caps receiver packing at $\phi_\mathrm{pack}$, and conserves single-step 3-D spherical iron inventory $\sum_m X_{\mathrm{fe,bulk},m} w_{\mathrm{3D},m}$ to $< 10^{-12}$.

In $\partial_t\phi_m + \nabla\cdot(\phi_m\mathbf{v}_\mathrm{matrix}) + \nabla\cdot(\phi_m\mathbf{v}_\mathrm{seg}) = 0$, 4th-order Runge-Kutta (RK4) marker advection handles $\mathbf{v}_\mathrm{matrix}$ while `apply_metal_segregation!` subcycles $\mathbf{v}_\mathrm{seg}$ using characteristic wave speed $v_\mathrm{char} = \max(v_\mathrm{seg}, |\partial q/\partial\phi_m|)$:

$$\Delta t_\mathrm{cfl} = \texttt{cfl\_settling}\cdot\frac{\min(\Delta x, \Delta y)}{\max_\mathrm{active\;faces} v_\mathrm{char}}$$

Default `cfl_settling` is $0.5$ (`max_subcycles = 2000`; reaching `2000` logs a warning and freezes remaining subcycle drift).
Subcycles weight markers by $w_{\mathrm{3D},m} = 2r_m$, retain immutable solid metal plus $\phi_\mathrm{trap}W_\mathrm{donor}$, cap receivers at $\phi_\mathrm{pack}W_\mathrm{recv}$, advect silicate volatiles and graphite upward by equal-volume counterflow ($F_\mathrm{sil} = -F_\mathrm{fe}$), and map updates back onto markers with discrete-maximum-principle bounds.

**Where this is checked.** [Core Formation](../validation/core_formation.md) verifies $< 2\times 10^{-6}$ multi-step 3-D spherical iron conservation in full percolation and droplet-settling runs.

### Gravitational Dissipation and Counterflow Sensible Heat

How much heat does sinking metal release, and how do descending iron and ascending silicate exchange enthalpy?
The short answer: realized face metal flux $J_\mathrm{realized}$ dissipates gravitational potential energy as local heat ([Monteux et al., 2009](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)), while equal-volume counterflow exchanges bare sensible enthalpy on every active face without creating energy in packed cores.

Volumetric dissipation $Q_\mathrm{diss}$ and cell counterflow sensible heating $Q_{\mathrm{sens},i}$ in $\text{W/m}^3$ (from substep enthalpy exchange $\Delta E_{D\to R} = [(\rho C_p)_m T_D^* - (\rho C_p)_s T_R^*]\Delta V$ normalized by rock-weight share $w_{c,i}/w_{\mathrm{full},i}$) combine into $Q_\mathrm{seg} = Q_\mathrm{diss} + Q_\mathrm{sens}$:

$$Q_\mathrm{diss} = \Delta\rho\,g\,J_\mathrm{realized}, \qquad Q_{\mathrm{sens},i} = \frac{w_{c,i}}{w_{\mathrm{full},i}}C_i^\mathrm{init}\frac{T_i^* - T_i^\mathrm{init}}{\Delta t}$$

Body-averaged dissipation warming scales as $R^2$ (rough estimate $\approx 0.01$ to $0.1\;\text{K}$ at $R = 50\;\text{km}$ and $\sim 10\;\text{K}$ at $R = 500\;\text{km}$, with stronger localized heating along concentrated descent channels).
**Known limit.** Counterflow conserves bare sensible capacities $(\rho C_p)_m$ and $(\rho C_p)_s$, omitting latent heat between cells of differing melt fraction.

**Where this is checked.** [Core Formation](../validation/core_formation.md) and `test/test_core_formation.jl`.

---

## Metal-Silicate Volatile Partitioning and Meteorite Mineralogy

### Empirical Partition Laws

Which experimental laws set $D_i^{\mathrm{met/sil}} = C_i^\mathrm{metal}/C_i^\mathrm{silicate}$ (parts-per-million by mass, ppmw, ratio) for carbon, nitrogen, hydrogen, and sulfur?
The short answer: primary high-$P$-$T$ experimental regressions set each element's Nernst coefficient from temperature $T$ in $\text{K}$, pressure $P$ (functions accept $\text{Pa}$; regression formulas use $\text{GPa}$), oxygen fugacity offset $\Delta\mathrm{IW}$ relative to the Iron-Wüstite (IW) buffer, melt polymerization $\mathrm{NBO/T}$ (non-bridging oxygens per tetrahedral cation, `metal_partition.silicate_nbot`), alloy composition ($w_\mathrm{Ni}$ from `alloy_ni_wt`, $w_\mathrm{S}, w_\mathrm{C}, w_\mathrm{Si}$), and $\mathrm{FeO}$ activity ([Tagawa et al., 2021](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Holzheid et al., 1997](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).
At planetesimal pressures C, N, and S partition into metal ($D_i > 1$), whereas H stays lithophile ($D_\mathrm{H} < 1$).

- **Carbon (`model_carbon = :li2016` default; [Li et al., 2016](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2019a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).** Blends oxidized and reduced branches ($P$ in $\text{GPa}$, melt molar water $X_{\mathrm{H_2O}}$ with $\Phi = 26.9 X_{\mathrm{H_2O}}$ for $X_{\mathrm{H_2O}} \le 0.050$ and $C^1$ log continuation above $0.050$) with sulfur suppression $\Delta_\mathrm{S} = -(0.0050/\ln 10)(100 w_\mathrm{S})^2$:

$$\log_{10} D_\mathrm{C,ox} = \frac{2920}{T} + \frac{115 P}{T} - 0.66\,\mathrm{NBO/T} - 0.15\,\Delta\mathrm{IW} - 0.17\,X_{\mathrm{H_2O}} - 2.9\,x_\mathrm{Ni} + 2.26$$

$$\log_{10} D_\mathrm{C,red} = 0.19\,\Delta\mathrm{IW} - \Phi(X_{\mathrm{H_2O}}) - 2.6\,x_\mathrm{Si} + 4.0, \qquad \log_{10} D_\mathrm{C} = -\frac{1}{4}\log_{10}\!\left(10^{-4\log_{10}D_\mathrm{C,ox}} + 10^{-4\log_{10}D_\mathrm{C,red}}\right) + \Delta_\mathrm{S}$$

- **Nitrogen (`:shi2022`; [Shi et al., 2022](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), where nitride $\mathrm{N}^{3-}$ stabilization in reduced melt lowers $D_\mathrm{N}$ at negative $\Delta\mathrm{IW}$), Hydrogen (`:tagawa2021`; [Tagawa et al., 2021](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Dasgupta et al., 2024](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), $M_\mathrm{sil} = 0.060\;\text{kg/mol}$, $1\;\text{wt}\%\;\mathrm{H_2O} \approx 1118.98\;\text{ppmw H}$), and Sulfur (`:boujibar2014`; [Boujibar et al., 2014](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Haughton et al., 1974](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).** Options (`:chi2014`, `:blanchard2022`, `non_henrian_carbon`, `:grewal2021`, `:grewal2019b`, `:malavergne2019`, `:clesi2018`, `:suer2017`, `:constant`, capped at $|\log_{10} D_i| \le 10$) appear in [Configuration Schema](../reference/config_schema.md#metal_partition) and [Core Geochemistry](../reference/benchmarks/core_geochemistry.md).

Dry reference values at $T = 1800\;\text{K}$, $P = 0.1\;\text{GPa}$, $\mathrm{NBO/T} = 2.2$, $w_\mathrm{Ni} = 0.05$, and $w_\mathrm{C} = 0.005$ show sulfur ($w_\mathrm{S} = 0.31$) suppressing $D_\mathrm{C}$ $115$-fold at $\Delta\mathrm{IW} = -2$ while lowering $D_\mathrm{N}$ $2.9$-fold:

| Element | $w_\mathrm{S}$ | $D_i$ at $\Delta\mathrm{IW} = 0$ | $D_i$ at $\Delta\mathrm{IW} = -2$ |
|:---|:---|:---|:---|
| C (`:li2016`) | $0$ | $200$ | $399$ |
| C (`:li2016`) | $0.31$ | $1.73$ | $3.46$ |
| N (`:shi2022`) | $0$ | $389$ | $44.7$ |
| N (`:shi2022`) | $0.31$ | $135$ | $15.5$ |
| H (`:tagawa2021`) | $0$ | $0.0154$ | $0.0487$ |
| H (`:tagawa2021`) | $0.31$ | $0.0189$ | $0.0598$ |
| S (`:boujibar2014`) | $0$ | $3.63$ | $8.98$ |
| S (`:boujibar2014`) | $0.31$ | $52.8$ | $51.4$ |

**Where this is checked.** `test/test_core_volatile_partitioning.jl`, [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md), and full regression equations in [Core Geochemistry](../reference/benchmarks/core_geochemistry.md).

### Alloy Solubility Ceilings, Mass Conservation, and Core Budgets

How do alloy saturation caps, marker equilibration, and advective core transport conserve volatile mass?
The short answer: `equilibrate_metal_silicate_volatiles!` solves a coupled fixed-point step under dynamic carbon and nitrogen alloy ceilings, mirrors every metal uptake into silicate depletion, and integrates 3-D core budgets and `rcore` over markers with $X_\mathrm{fe,bulk} \ge \phi_\mathrm{cut}$.

With `dynamic_saturation_caps = true` (default, $1\;\text{wt}\% = 10^4\;\text{ppmw}$, $P$ in $\text{GPa}$), graphite and nitrogen ceilings follow [Tsuno et al. (2018)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) and [Speelmanns et al. (2018)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry):

$$\ln(C_{\mathrm{C,sat,wt}\%}) = -33.59 - \frac{2726}{T} - \frac{38.7 P}{T} + 7.51\ln\!\big(100(1 - w_\mathrm{S})\big) + 0.48\ln\!\big(100(1 - w_\mathrm{Ni})\big) + 5.5\ln(1 - w_\mathrm{Si})$$

$$C_{\mathrm{N,sat,wt}\%} = \left(1.23\,P^{0.88} + \exp\!\left[\frac{1120}{T - 273.15} - 2.2\right]\right)(1 - w_\mathrm{S})^{1.5}$$

In $C_\mathrm{N,sat}$, $P$ floors at $10^{-3}\;\text{GPa}$ and Celsius argument $T - 273.15$ clamps to $[600, 5000]\;^\circ\text{C}$ ($873.15$ to $5273.15\;\text{K}$); dynamic $C_\mathrm{C,sat}$ and $C_\mathrm{N,sat}$ clamp to $[500, 10^5]$ and $[500, 2\times 10^5]\;\text{ppmw}$ (fixed caps $7\times 10^4$ and $4\times 10^4\;\text{ppmw}$ when `false`; S and H caps $3.65\times 10^5$ and $10^4\;\text{ppmw}$).
With $m_\mathrm{sil} = (1 - X_\mathrm{fe,bulk})\rho_\mathrm{sil}$, $m_\mathrm{met} = X_\mathrm{fe,bulk}\rho_\mathrm{met}$, and $F_\mathrm{melt,eff} = \max(F_m, 10^{-4})$, unconstrained $C_{i,\mathrm{sil\_melt}}^\mathrm{eq} = (m_\mathrm{sil}C_{i,\mathrm{sil}} + m_\mathrm{met}C_{i,\mathrm{met}})/(m_\mathrm{sil}F_\mathrm{melt,eff} + D_i m_\mathrm{met})$ (bulk silicate target $C_{i,\mathrm{sil}}^\mathrm{eq} = F_m C_{i,\mathrm{sil\_melt}}^\mathrm{eq}$, $C_{i,\mathrm{met}}^\mathrm{eq} = D_i C_{i,\mathrm{sil\_melt}}^\mathrm{eq}$) relaxes via $\Delta C_{i,\mathrm{met}} = \alpha_\mathrm{eq}(C_{i,\mathrm{met}}^\mathrm{eq} - C_{i,\mathrm{met}})$ (`metal_partition.equilibration_rate`) and $\Delta C_{i,\mathrm{sil}} = -\Delta C_{i,\mathrm{met}}(m_\mathrm{met}/m_\mathrm{sil})$.

During segregation, donor metal fluxes $F_{k} = F_\mathrm{fe} X_{\mathrm{fe},k,\mathrm{donor}}$ carry dissolved $k \in \{\mathrm{H}, \mathrm{C}, \mathrm{N}, \mathrm{S}\}$ via $M_{\mathrm{fe},k}^{n+1} = M_{\mathrm{fe},k}^n + \Delta t_\mathrm{sub}(F_{w,k} - F_{e,k} + F_{n,k} - F_{s,k})$.
With `dynamic_sulfur_density = true`, local $w_S = \mathrm{clamp}(X_{\mathrm{fe,S}}\cdot 10^{-6}, 0, 0.40)$ feeds back into alloy density (so sulfur-poor metal is denser and segregates faster).
On telemetry, snapshot, and active hydrothermal steps, `compute_core_volatile_budgets` sums $M_{\mathrm{core},k} = \sum X_{\mathrm{fe,bulk},m}\rho_\mathrm{metal}V_m(X_{\mathrm{fe},k,m}\cdot 10^{-6})$ and $M_\mathrm{core,metal} = \sum X_{\mathrm{fe,bulk},m}\rho_\mathrm{metal}V_m$ ($V_m = A_m(2r_m)$, giving $w_{\mathrm{core},k} = M_{\mathrm{core},k}/M_\mathrm{core,metal}$ for IIAB/IIIAB/IVA/IVB iron-meteorite comparison) over markers with $X_{\mathrm{fe,bulk},m} \ge \phi_\mathrm{cut}$ (`metal_partition.phi_core_threshold = 0.40`) and updates `state.accumulators.rcore` $= (3V_\mathrm{core}/4\pi)^{1/3}$ as the inner hydrothermal boundary (`compute_core_radius` is a standalone packed-mass helper).

**Where this is checked.** [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md), [Core Formation Benchmark](../reference/benchmarks/core_formation.md), and `test/test_core_volatile_partitioning.jl`.

### Normative Accessory Minerals and Meteorite Classification

How are cooled alloy compositions mapped onto iron-meteorite mineral assemblages and parent-body classes?
The short answer: below $T_\mathrm{eutectic} \approx 1213\;\text{K}$ ([Chabot and Drake, 1999](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)), `src/physics/metal_partitioning.jl` converts alloy S, P, C, and N stoichiometrically into troilite, schreibersite, cohenite/graphite, and nitrides, dissolving them linearly over $[T_\mathrm{eutectic}, T_\mathrm{eutectic} + \Delta T_\mathrm{transition}]$ and classifying core/crust segregation states.

- **Stoichiometric sub-eutectic phases (`compute_normative_mineral_assemblage`).** Troilite $\mathrm{FeS}$ ($w_\mathrm{troilite} \approx 2.742\,w_S$), schreibersite $(\mathrm{Fe,Ni})_3\mathrm{P}$ at $x_\mathrm{Ni} = 0.25$ ($w_\mathrm{schreibersite} \approx 6.478\,w_P$), cohenite $(\mathrm{Fe,Ni})_3\mathrm{C}$ up to $w_{\mathrm{C},\max} \approx 0.0667$ plus excess graphite, nitrides ($\mathrm{Fe_4N}$, $\mathrm{CrN}$, $\mathrm{TiN}$), and residual Fe-Ni matrix, scaled by $F_\mathrm{solid}(T) = 1 - (T - T_\mathrm{eutectic})/\Delta T_\mathrm{transition}$ during melting.
- **Regional affinity (`compute_regional_mineral_modes`, [Benedix et al., 1998](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Benedix et al., 2000](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).** Classifies magmatic differentiated bodies ($f_\mathrm{molten,core} \ge 0.80$, $f_\mathrm{metal,core} \ge 0.40$, $f_\mathrm{solid,crust} \le 0.005$: groups IIIAB, IVA, IVB), primitive incomplete bodies ($f_\mathrm{molten,core} \le 0.60$, $f_\mathrm{solid,crust} \ge 0.01$: IAB, winonaites), and transitional states (cooling-rate and chondrite petrologic-type diagnostics live in `src/physics/meteorite_suite.jl`; full keys in [Configuration Schema](../reference/config_schema.md#coreformation)).

**Where this is checked.** `test/test_normative_accessory_minerals.jl` tests stoichiometry, thermal dissolution, and classification thresholds.
