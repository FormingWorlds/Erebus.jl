# Iron Core Formation and Metal Segregation

Core differentiation separates dense Fe-Ni-S alloy from lighter silicate rock and reshapes the thermal budget, volatile inventory, and meteorite mineralogy of an early-formed planetesimal.
While the binary Fe-FeS eutectic lies near 1261 K, minor nickel, phosphorus, and carbon lower alloy melting onset to about 1213 K (940 $^\circ\text{C}$).
Liquid metal drains inward first by porous Darcy percolation through solid silicate ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)) and then as fast hindered Stokes droplets once silicate melting disaggregates the rock matrix ([Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)).
Sinking metal releases gravitational potential energy as heat, exchanges sensible enthalpy and siderophile volatiles (C, N, H, S) with coexisting silicate melt, and builds the central metallic core.

Configuration options and parameter bounds appear in [Configuration Schema](../reference/config_schema.md#coreformation).

---

## Metal Melting Thermodynamics

### Eutectic Melting Window and Liquid Alloy Density

Metallic alloy melts progressively across a narrow 50 K eutectic melting window starting at 1213 K, absorbing metal fusion latent heat through an augmented apparent heat capacity.
The mobile liquid metal volume fraction $\phi_m$ on each rock parcel equals its bulk metal volume share $X_\mathrm{fe,bulk}$ multiplied by the temperature-dependent alloy melt fraction $F_\mathrm{fe}(T) \in [0, 1]$:

$$F_\mathrm{fe}(T) = \mathrm{clamp}\!\left(\frac{T - T_\mathrm{eutectic}}{\Delta T_\mathrm{metal}},\,0,\,1\right), \qquad \phi_m = X_\mathrm{fe,bulk}\,F_\mathrm{fe}(T)$$

Dissolved sulfur strongly lightens liquid iron: raising sulfur content from pure iron to a 31 wt % sulfur eutectic lowers reference liquid alloy density from about $7020\;\text{kg/m}^3$ down to roughly $5450\;\text{kg/m}^3$ ([Sanloup et al., 2000](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Morard et al., 2014](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)), reducing the buoyancy contrast that drives core drainage.

### Interaction with Dry Porous Sintering

When the dry cold-pressing and hot-sintering porosity model is active ([Porosity: Cold Pressing & Hot Sintering](porosity_sintering.md)), open void space lowers bulk density and thermal conductivity and blocks liquid iron migration until hot sintering closes dry pores below 0.1 % porosity ([Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering); [Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
Because sintering activates around 700 K well below the 1213 K metal eutectic, pressurized interior shells sinter shut before iron melts, while cold porous outer crusts hold their unmelted metal locked in place.

!!! details "Alloy density equations of state, mixture rules, and known limits"
    Defaults are `coreformation.T_eutectic = 1213.0 K`, `dT_metal = 50.0 K`, and `L_metal = 2.7e5 J/kg`.
    Under `coreformation.metal_density_mode` (`sulfur_fraction` $= w_S = 0.31 \in [0, 0.40]$, $T_0 = 1500\;\text{K}$, $\alpha_m = 10^{-4}\;\text{K}^{-1}$, $K_T = 65\;\text{GPa}$), `:sanloup2000` (default) sets $\rho_0(w_S) = 7020.0 - 5050.0\,w_S$, `:morard2014` sets $7020.0(1 - 0.72\,w_S)$, and `:constant` fixes `rho_metal = 5450.0 kg/m^3`, giving $\rho_\mathrm{liquid}(T,P) = \rho_0(w_S)\max(0.5, 1 - \alpha_m(T - T_0) + P/K_T)$ blended with `rho_metal_solid = 5700 kg/m^3`.
    Under `porosity.model = :henke2012`, `validate_config` enforces `porosity.T_sinter < coreformation.T_eutectic` and `materials.tkm0[1:2] < coreformation.T_eutectic`, immobilizing metal where $\phi_d \ge 10^{-3}$.

**Known limits.**
- The model recomputes the mobile liquid metal share from current temperature after each step without tracking refractory solid-iron enrichment, so holding rock below the metal liquidus for extended periods can drain residual metal below its initial equilibrium melt fraction.
- Under the dry Henke porosity model at fixed outer radius, pore closure raises total solid grain mass while keeping the 3-D volume-weighted iron inventory constant.

**Where this is checked.** [Core Formation](../validation/core_formation.md), `test/test_core_formation.jl`, and `test/test_porosity_henke.jl`.

---

## Segregation Regimes

### Porous Percolation Through Solid Silicate

How can liquid iron drain through a solid silicate framework despite high interfacial surface tension?
Non-wetting dihedral angles above $60^\circ$ pinch small melt pockets off at grain corners until molten metal exceeds a 5 % interconnected percolation threshold ([Yoshino et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
Above that connectivity threshold, buoyancy drives slow interstitial Darcy percolation down the local gravity vector:

$$v_\mathrm{perc} = \frac{k_\mathrm{metal}(\phi_m)}{\phi_m\eta_\mathrm{metal}}\Delta\rho\,g$$

Here $k_\mathrm{metal}(\phi_m)$ is the modified Kozeny-Carman metal permeability above the percolation threshold, $\eta_\mathrm{metal}$ is liquid iron viscosity ($10^{-2}\;\text{Pa}\cdot\text{s}$), and $\Delta\rho$ is the metal-silicate density contrast.
Capillary pinning leaves a small 2 % residual trapped metal fraction behind in unmelted rock until silicate melting disaggregates the grain framework.

### Hindered Stokes Droplet Settling in Magma Oceans

Once silicate melting passes the 40 % crystal disaggregation threshold, the solid matrix breaks apart into a low-viscosity magma suspension ([Roscoe, 1952](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Solomatov, 2015](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
Liquid iron breaks up into centimeter- to decimeter-scale droplets set by a capillary balance between buoyancy and metal-silicate surface tension (clamped between 0.2 mm and 10 cm diameter; [Stevenson, 1990](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Rubie et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Deguen et al., 2011](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Deguen et al., 2014](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
Those droplets settle quickly toward the center at hindered Stokes terminal speed ([Richardson and Zaki, 1954](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
The model lets them slow down smoothly as the metal fraction approaches 65 %, where inflow stops.
A cubic Hermite transition blends porous percolation into droplet settling between 40 % and 50 % silicate melt fraction (distinct from the 35 % to 45 % transition band used for buoyant silicate melt percolation).

!!! details "Percolation permeability, Roscoe suspension viscosity, and Weber droplet equations"
    In `[coreformation]`, `validate_config` enforces $F_\mathrm{settle\_start} \le F_\mathrm{perc\_end}$ (`0.40 <= 0.50`, opposite to `[magma_transport]`).
    For $\phi_m > \max(\phi_\mathrm{crit,perc}, \phi_\mathrm{trap})$ (`phi_crit_perc = 0.05`, `phi_residual = 0.02` ramped to $0$ over $[0.40, 0.50]$ when `settling_active = true`), $k_\mathrm{metal}(\phi_m) = k_\mathrm{ref}[(\phi_m - \phi_\mathrm{crit,perc})/\phi_0]^3 [1 - (\phi_m - \phi_\mathrm{crit,perc})]^{-2}(1 - \phi_0)^2$ (`k_metal_ref = 1e-9 m^2`, `phi0 = 0.10`).

    Above `melting.phi_crit = 0.40`, `compute_silicate_suspension_viscosity` blends $\eta_s e^{-\alpha_\eta F_m}$ onto $\eta_\mathrm{roscoe} = \eta_\mathrm{melt}\max(1 - (1 - F_m)/(1 - \phi_\mathrm{crit}), 10^{-12})^{-2.5}$ (clamped between $\min(0.01, \eta_\mathrm{melt})$ and `solver.etamax = 1e23 Pa s`, bypassing `solver.etamin`).
    Stokes speed $v_\mathrm{stokes} = \tfrac{2}{9}\Delta\rho\,g\,r_\mathrm{drop}^2 C_\mathrm{HR}/\eta_\mathrm{susp}$ (`hadamard_rybczynski = false` sets $C_\mathrm{HR} = 1$) uses `droplet_size_mode = :capillary_mean` ($2r_\mathrm{drop} = \sqrt{\mathrm{We}_\mathrm{crit}\sigma/[\Delta\rho\,g]}$, `We_crit = 10`, `sigma_metal_silicate = 1.0 N/m`, clamped to `[2e-4, 0.1] m`), `:weber_turbulent`, or `:fixed` (`5e-3 m`), multiplied by Richardson-Zaki hindrance $(1 - \phi_m/0.65)^{4.5}$ and Hermite weight $\xi = 3s^2 - 2s^3$.

**Where this is checked.** [Core Formation](../validation/core_formation.md) and `test/test_core_formation.jl`.

---

## Drift-Flux Subcycling and Energetics

### Conservative Godunov Subcycling in 3-D Spherical Geometry

At low metal fractions, more droplets carry more metal toward the centre.
At high fractions the droplets slow each other down, so a rise in metal fraction can reduce the flux.
A sharp change in metal fraction can then move outward while the metal flows inward.
The model therefore splits each time step into shorter transport steps, called subcycles, and the speed of these changes limits their length.
In each subcycle the Godunov method computes the flux across every cell face, and an equal volume of silicate flows outward.
With `geometry.spherical_metric = true`, marker weights that grow with the distance from the centre turn the sums over the 2-D grid into volumes of a 3-D sphere.
The [core formation tests](../validation/core_formation.md) report the drift in total metal volume separately for percolation and droplet settling.
The recorded drift is larger for droplet settling.

### Metal That Forms in a Full Cell

The packing limit $\phi_\mathrm{pack} = 0.65$ (config key `phi_pack`) is the metal volume fraction at which the model stops the inflow.
Chemical reactions can still form metal inside a cell that is already full.
Organic carbon takes oxygen from iron oxide, and molten rock exchanges iron with the metal ([Redox, Partitioning & Mineralogy](redox_partitioning_mineralogy.md)).
The exchange can also use up metal.
A cell at or above the limit behaves as follows.

- No metal flows in.
- Liquid metal can flow out into the next cell toward the centre, if that cell is below the limit.
- The flow never cuts off the extra metal, because the iron formed there.

With metal flow active, the solver rejects a nonfinite fraction or a value outside $[0,1]$ with a `DomainError`.
It also rejects pure metal when $\phi_\mathrm{pack} < 1$.

**Known limit.** Metal flow moves metal and silicate, but it does not move the iron oxide of the displaced silicate.
The flow test uses uniform silicate density and uniform oxidised iron per kilogram of dry rock.
With these assumptions the total iron follows from the total metal volume.
The test does not cover rock with different compositions or densities.
A reaction keeps the iron per kilogram of dry rock, but the volume of the marker also stays the same.
Metal is denser than the silicate that it replaces, so new metal slightly raises the iron per cubic metre of the marker.

**Where this is checked.** [Metal in a core that is already full](../validation/core_formation.md#Metal-in-a-core-that-is-already-full) and `test/test_redox_metal.jl`.

### Gravitational Heating and Counterflow Sensible Heat

As dense liquid iron sinks and lighter silicate rises to replace it, lost gravitational potential energy dissipates locally into viscous frictional heat ([Monteux et al., 2009](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)):

$$Q_\mathrm{diss} = \Delta\rho\,g\,J_\mathrm{realized}$$

Here $Q_\mathrm{diss}$ is the volumetric heating rate in $\text{W/m}^3$ and $J_\mathrm{realized}$ is the realized volumetric metal flux across each cell face in m/s.
Simultaneously, equal-volume metal-silicate counterflow exchanges sensible heat between donor and receiver cells without generating artificial heat once the core packs shut.
Body-averaged gravitational warming scales with the square of planetesimal radius, rising from under 0.1 K on 50 km bodies to roughly 10 K on 500 km embryos.

!!! details "Characteristic CFL bound, counterflow enthalpy exchange, and known limit"
    In `apply_metal_segregation!`, characteristic wave speed $v_\mathrm{char} = \max(v_\mathrm{seg}, |\partial q/\partial\phi_m|)$ sets $\Delta t_\mathrm{cfl} = \texttt{cfl\_settling}\cdot\min(\Delta x, \Delta y)/\max v_\mathrm{char}$ (`cfl_settling = 0.5`, `max_subcycles = 2000`) with 3-D marker weights $w_{\mathrm{3D},m} = 2r_m$ and single-step iron conservation $< 10^{-12}$.
    Substep counterflow sensible exchange $\Delta E_{D\to R} = [(\rho C_p)_m T_D^* - (\rho C_p)_s T_R^*]\Delta V$ adds $Q_{\mathrm{sens},i} = (w_{c,i}/w_{\mathrm{full},i})C_i^\mathrm{init}(T_i^* - T_i^\mathrm{init})/\Delta t$ to $Q_\mathrm{seg} = Q_\mathrm{diss} + Q_\mathrm{sens}$.

**Known limit.** Counterflow exchanges bare sensible heat capacities $(\rho C_p)_m$ and $(\rho C_p)_s$, omitting latent heat differences between cells of unequal melt fraction.

**Where this is checked.** [Core Formation](../validation/core_formation.md) and `test/test_core_formation.jl`.

---

## Metal-Silicate Volatile Partitioning and Core Budgets

### Reference Partition Behavior and Sulfur Exclusion

Sinking metallic liquid scavenges siderophile volatiles from coexisting silicate magma according to each element's Nernst mass partition coefficient $D_i = C_i^\mathrm{metal}/C_i^\mathrm{silicate}$ ([Holzheid et al., 1997](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Li et al., 2016](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2019a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Tagawa et al., 2021](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Shi et al., 2022](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Boujibar et al., 2014](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).
Here $\Delta\mathrm{IW}$ is the base-10 logarithmic oxygen fugacity offset relative to the Iron-Wüstite (IW) mineral buffer ([Redox, Partitioning & Mineralogy](redox_partitioning_mineralogy.md)).
At low planetesimal pressures (0.1 GPa and 1800 K), carbon and nitrogen strongly favor sulfur-free metallic iron, sulfur partitions strongly into sulfur-bearing alloy, and hydrogen remains lithophile in the silicate melt.
Dissolved alloy sulfur strongly expels carbon while reducing nitrogen uptake more gently:

| Element and default model | Alloy sulfur fraction $w_\mathrm{S}$ | $D_i$ at $\Delta\mathrm{IW} = 0$ | $D_i$ at $\Delta\mathrm{IW} = -2$ |
|:---|:---|:---|:---|
| Carbon (`:li2016`) | 0 | 200 | 399 |
| Carbon (`:li2016`) | 0.31 | 1.73 | 3.46 |
| Nitrogen (`:shi2022`) | 0 | 389 | 44.7 |
| Nitrogen (`:shi2022`) | 0.31 | 135 | 15.5 |
| Hydrogen (`:tagawa2021`) | 0 | 0.0154 | 0.0487 |
| Hydrogen (`:tagawa2021`) | 0.31 | 0.0189 | 0.0598 |
| Sulfur (`:boujibar2014`) | 0 | 3.63 | 8.98 |
| Sulfur (`:boujibar2014`) | 0.31 | 52.8 | 51.4 |

Full thermodynamic regressions for all default and selectable C, N, H, and S partition laws appear in [Redox, Partitioning & Mineralogy](redox_partitioning_mineralogy.md).

!!! details "Default `:li2016` carbon regression formula"
    At dry reference state $T = 1800\;\text{K}$, $P = 0.1\;\text{GPa}$, $\mathrm{NBO/T} = 2.2$, $w_\mathrm{Ni} = 0.05$, and $w_\mathrm{C} = 0.005$ ($M_\mathrm{sil} = 0.060\;\text{kg/mol}$, $1\;\text{wt}\%\;\mathrm{H_2O} \approx 1118.98\;\text{ppmw H}$; [Dasgupta et al., 2024](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), `model_carbon = :li2016` combines $\log_{10} D_\mathrm{C,ox} = 2920/T + 115 P/T - 0.66\,\mathrm{NBO/T} - 0.15\Delta\mathrm{IW} - 0.17 X_{\mathrm{H_2O}} - 2.9 x_\mathrm{Ni} + 2.26$ and $\log_{10} D_\mathrm{C,red} = 0.19\Delta\mathrm{IW} - \Phi(X_{\mathrm{H_2O}}) - 2.6 x_\mathrm{Si} + 4.0$ ($\Phi = 26.9 X_{\mathrm{H_2O}}$ up to $0.050$ with $C^1$ log continuation above) via $\log_{10} D_\mathrm{C} = -\tfrac{1}{4}\log_{10}(10^{-4\log_{10}D_\mathrm{C,ox}} + 10^{-4\log_{10}D_\mathrm{C,red}}) - (0.0050/\ln 10)(100 w_\mathrm{S})^2$.

**Where this is checked.** `test/test_core_volatile_partitioning.jl` and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md).

### Alloy Saturation Ceilings, Core Radius, and Meteorite Mineralogy

Liquid iron cannot dissolve unlimited carbon or nitrogen: as alloy sulfur rises, graphite and $\mathrm{N_2}$ saturation ceilings drop sharply ([Speelmanns et al., 2018](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Tsuno et al., 2018](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).
During metal segregation, every volatile mass increment absorbed into sinking metal subtracts an equal mass from coexisting silicate, advects inward with donor metal fluxes, and feeds dissolved sulfur back into local liquid alloy density.

Integrating 3-D spherical marker volumes over all metal-rich core markers ($X_\mathrm{fe,bulk} \ge 0.40$ by default) tracks bulk core H, C, N, and S concentrations alongside the spherical core radius $R_\mathrm{core}$.
That core radius also sets the inner base of the subgrid hydrothermal aquifer.
Once the core cools below 1213 K, dissolved light elements crystallize stoichiometrically into troilite, schreibersite, nitrides, cohenite, and graphite for comparison against magmatic iron meteorites (IIAB, IIIAB, IVA, IVB) and primitive IAB irons and related winonaite achondrites ([Scott, 1972](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Benedix et al., 1998](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Chabot and Drake, 1999](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Benedix et al., 2000](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); see [Redox, Partitioning & Mineralogy](redox_partitioning_mineralogy.md)).

!!! details "Dynamic saturation ceiling formulas, mass balance, and core integration"
    With `dynamic_saturation_caps = true` (default), `equilibrate_metal_silicate_volatiles!` caps carbon via $\ln C_{\mathrm{C,sat,wt}\%} = -33.59 - 2726/T - 38.7 P/T + 7.51\ln(100[1 - w_{\mathrm{S}}]) + 0.48\ln(100[1 - w_{\mathrm{Ni}}]) + 5.5\ln(1 - w_{\mathrm{Si}})$ (clamped to $[500, 10^5]\;\text{ppmw}$) and nitrogen via $C_{\mathrm{N,sat,wt}\%} = (1.23 P^{0.88} + \exp[1120/(T - 273.15) - 2.2])(1 - w_{\mathrm{S}})^{1.5}$ ($P \ge 10^{-3}\;\text{GPa}$, $T - 273.15 \in [600, 5000]\;{}^{\circ}\text{C}$, clamped to $[500, 2\times 10^5]\;\text{ppmw}$; fixed C and N caps $7\times 10^4$ and $4\times 10^4\;\text{ppmw}$ when `false`, while S and H caps $3.65\times 10^5$ and $10^4\;\text{ppmw}$ apply in both modes).

    Mass exchange $\Delta C_{i,\mathrm{sil}} = -\Delta C_{i,\mathrm{met}}(m_\mathrm{met}/m_\mathrm{sil})$ relaxes at `metal_partition.equilibration_rate`, donor fluxes advect $F_k = F_\mathrm{fe} X_{\mathrm{fe},k,\mathrm{donor}}$ (`dynamic_sulfur_density = true` updates $w_S \in [0, 0.40]$), and `compute_core_volatile_budgets` integrates 3-D volumes $V_m = A_m(2r_m)$ over $X_{\mathrm{fe,bulk},m} \ge \texttt{phi\_core\_threshold}$ (`0.40`) to update `state.accumulators.rcore` $= (3V_\mathrm{core}/4\pi)^{1/3}$.

**Where this is checked.** [Core Formation](../validation/core_formation.md), [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md), `test/test_core_volatile_partitioning.jl`, and `test/test_normative_accessory_minerals.jl`.
