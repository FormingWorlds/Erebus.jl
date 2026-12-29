# Iron Core Formation and Metal Segregation

Core differentiation separates dense Fe-Ni-S alloy from lighter silicate rock and reshapes the thermal budget, volatile inventory, and meteorite mineralogy of an early-formed planetesimal.
Rock holds its metal as grains of iron and of the iron sulfide FeS, and the 2 together start to melt near 1263 K, far below the melting point of either.
Liquid metal drains inward first by porous Darcy percolation through solid silicate ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)) and then as fast hindered Stokes droplets once silicate melting disaggregates the rock matrix ([Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)).
Sinking metal releases gravitational potential energy as heat, exchanges sensible enthalpy and siderophile volatiles (C, N, H, S) with coexisting silicate melt, and builds the central metallic core.

Configuration options and parameter bounds appear in [Configuration Schema](../reference/config_schema.md#coreformation).

---

## Metal Melting Thermodynamics

### Iron, FeS and FeO of the Rock

Rock holds its metal as grains of free iron and grains of iron sulfide (FeS).
The section [`[rock_mix]`](../reference/config_schema.md#rock_mix) sets the free iron, the FeS and the FeO of the silicate in weight percent of the dry rock.
Without any input the rock holds 12 % iron, 8 % FeS and 7 % FeO.
The other 80 % are silicate, which includes the FeO.

Iron and FeS lie side by side as grains, and together they are the *metal phase*.
The sulfur share $w_\mathrm{S}$ is the mass of sulfur over the mass of the metal phase:

$$w_\mathrm{S} = \frac{M_\mathrm{S}}{M_\mathrm{FeS}}\,\frac{w_\mathrm{FeS}}{w_\mathrm{Fe} + w_\mathrm{FeS}}$$

Here $w_\mathrm{Fe}$ and $w_\mathrm{FeS}$ are the 2 inputs, and $M_\mathrm{S}/M_\mathrm{FeS} = 0.365$ is the molar mass of sulfur over that of FeS, the sulfur share of pure FeS.
The volume of the metal phase is the volume of its iron ($7874\;\text{kg/m}^3$) plus the volume of its FeS ($4830\;\text{kg/m}^3$; [Robie and Hemingway, 1995](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)).
The default rock therefore holds 11.6 % metal by volume.
When the FeO is not given, it is 13 % minus half of the free iron, and 0 above 26 % iron.
Rock with more free iron therefore holds less oxidized iron:

| Free iron, FeS, FeO [wt%] | Metal [vol%] | Sulfur of the metal [wt%] | Density without pores [kg/m³] | All metal molten at [K] |
|:---|:---|:---|:---|:---|
| 0, 16, 13 | 11.5 | 36.5 | 3476 | 1513 |
| 6, 12, 10 | 11.6 | 24.3 | 3559 | 1582 |
| 12, 8, 7 | 11.6 | 14.6 | 3647 | 1648 |
| 18, 3, 4 | 10.8 | 5.2 | 3725 | 1711 |

Only free iron counts as $\mathrm{Fe}^0$ in the [redox state](redox_partitioning_mineralogy.md).
The decay heat of $^{60}\mathrm{Fe}$ depends on the iron in each marker, including iron in FeS and in the silicate.
Accreted rock supplies its own iron, and a reaction that transfers iron between phases leaves the total number of iron atoms unchanged.
Rock that a growing body takes up holds the same mix, unless [`[accretion]`](../reference/config_schema.md#accretion) gives amounts of its own.
When metal flows between rocks with different FeO contents, the model can gain or lose iron.
The [metal flow balance](../validation/rock_mix.md#Melt-that-takes-its-sulfur-along) measures this change.

### Melting of Iron with FeS

The iron and the FeS of a rock melt together, and the FeS decides how much melts first.
A mixture of iron and FeS melts at the *eutectic*, 1263 K, although iron alone melts at 1809 K and FeS alone at 1463 K.
The first melt has a fixed composition with 33 wt% sulfur, whatever the rock holds.
Rock with much iron and little FeS therefore makes little melt: the FeS runs out, and the rest of the iron stays solid.

The *liquidus* $T_\mathrm{liq}$ is the temperature above which the whole metal phase is liquid.
From pure iron to the eutectic it follows a fit to experiments at 1 bar ([Buono and Walker, 2011](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation), Eq. 1).
The fit takes $x$, the moles of FeS over the moles of FeS and free iron, and gives $T_\mathrm{liq}$ in K:

$$T_\mathrm{liq}(x) = 1808.9 - 1412\,x + 4610.8\,x^2 - 6349.1\,x^3 + 2370.4\,x^4$$

The sulfur share follows as $w_\mathrm{S} = x M_\mathrm{S}/(M_\mathrm{Fe} + x M_\mathrm{S})$, with the molar masses $M_\mathrm{Fe}$ and $M_\mathrm{S}$ of iron and sulfur.
Between the eutectic and FeS the model draws a straight line in the sulfur share to 1463 K; this line is an assumption.

Between the eutectic temperature and the liquidus, a solid lies beside a melt with the sulfur share $w_\mathrm{liq}(T)$ of the liquidus.
Below 33 wt% sulfur the solid is iron, and all sulfur is in the melt.
Above 33 wt% the solid is FeS, with the sulfur share $w_\mathrm{S,FeS} = 0.365$.
The molten share $F$ of the metal phase follows from the sulfur balance (the *lever rule*), first with solid iron and then with solid FeS:

$$F = \min\!\left(1,\;\frac{w_\mathrm{S}}{w_\mathrm{liq}(T)}\right), \qquad F = \min\!\left(1,\;\frac{w_\mathrm{S,FeS} - w_\mathrm{S}}{w_\mathrm{S,FeS} - w_\mathrm{liq}(T)}\right)$$

Both formulas hold from 1313 K on, except for metal close to pure iron or pure FeS (see the box below).
Between 1263 and 1313 K the first melt forms gradually, and $F$ is multiplied by $(T - 1263\;\text{K})/50\;\text{K}$.

**Worked example.**
The metal of the default rock holds 14.6 wt% sulfur.
At 1313 K the liquidus melt holds 32.2 wt%, so $F = 0.146/0.322 = 0.45$ of the metal is liquid.
This is 9.1 % of the weight and 6.5 % of the volume of the rock, just above the 5 % at which the melt starts to flow.
At the same temperature, with 18 % iron and 3 % FeS only 2.5 % of the volume melts, so the metal stays in place until the silicate melts too.

!!! details "Melting range, end members and heat of fusion"
    - **Melting range.** The eutectic melt forms over `dT_metal` $= 50$ K above 1263 K and not at 1 temperature, which keeps the heat of fusion resolved in time.
    - **Nearly pure iron or FeS.** Such a metal phase would melt at 1 temperature.
      Its last part melts over the same 50 K instead; pure FeS melts from 1463 K to 1513 K.
    - **Heat of fusion.** Each kg of metal that melts takes `L_metal` $= 2.7\times 10^5$ J, whatever its sulfur.
      The heat capacity of the metal holds this as $L\,\mathrm{d}F/\mathrm{d}T$.

### Metal Given as 1 Alloy

With `coreformation.Xfe_bulk` the metal is a share by volume $X_\mathrm{fe,bulk}$ of 1 alloy, and not a mixture of iron and FeS.
The alloy melts evenly from `T_eutectic` $= 1213$ K to $1263$ K:

$$F = \mathrm{clamp}\!\left(\frac{T - T_\mathrm{eutectic}}{\Delta T_\mathrm{metal}},\,0,\,1\right)$$

The lower temperature stands for nickel, phosphorus and carbon in the alloy.
Solid metal has `rho_metal_solid` $= 5700\;\text{kg/m}^3$, and the density of the metal goes from solid to liquid in proportion to $F$.
The sulfur share is `sulfur_fraction` $= 0.31$, and the silicate holds 15 wt% FeO.

**Known limit.** The model computes the liquid share from the temperature after each step and does not remember that solid metal stayed behind.
Rock that stays between 1213 and 1263 K for a long time can therefore lose more metal than was molten.

### Melt That Takes Its Sulfur Along

The melt takes most of the sulfur to the core, and solid iron stays behind.
Melt that leaves a cell takes iron and FeS in the ratio of the liquidus, and the solid iron stays.
Each marker therefore keeps count of its metal and of its sulfur (`Xfe_S_m`, in ppm of the metal), and the body keeps its iron and its FeS to rounding.
Rock that lost its melt holds less sulfur, so it melts less when it is heated again; the core takes up melt and gets more sulfur than the rock had.
The liquid is lighter when it holds more sulfur: $5500\;\text{kg/m}^3$ for the first melt at 1313 K against about $6800\;\text{kg/m}^3$ for pure liquid iron at 1809 K, from the default density law ([Sanloup et al., 2000](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).

!!! details "Density of liquid metal"
    `coreformation.metal_density_mode` selects $\rho_0(w_\mathrm{S})$ with $T_0 = 1500\;\text{K}$, $\alpha_m = 10^{-4}\;\text{K}^{-1}$ and $K_T = 65\;\text{GPa}$: `:sanloup2000` (default) sets $7020 - 5050\,w_\mathrm{S}$, `:morard2014` sets $7020\,(1 - 0.72\,w_\mathrm{S})$, and `:constant` fixes `rho_metal` $= 5450\;\text{kg/m}^3$ (with `Xfe_bulk` only).
    Then $\rho_\mathrm{liquid}(T,P) = \rho_0\,\max(0.5,\,1 - \alpha_m(T - T_0) + P/K_T)$.
    The volume of the metal of a marker counts iron and FeS with the densities of their solids, also when they are molten, so that melting changes no volume.

### Known Limits of the Metal Melting

- **The sulfur of the first melt is not certain.** The fit of [Buono and Walker (2011)](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation) gives 33.1 wt% at 1263 K.
  The assessment of [Waldner and Pelton (2005)](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation) lists 31.6 wt% at 1261 K and calculates 30.7 wt%.
  With their values the first melt of the default rock is 9.2 or 9.5 % of its weight, not 8.8 %.
  More melt flows sooner, so the time of core formation carries this error.
- **Nickel is left out.** The metal of meteorites holds some nickel.
  With phosphorus and carbon it lowers the start of melting by tens of K, so a real core can start to form somewhat earlier than in the model.
- **Solid iron does not sink.** In rock with much silicate melt, grains of solid iron would sink as well.
  The model moves liquid metal only.
- **Sulfur is mixed within a cell.** Each marker of a cell with flow gets the mean sulfur of the metal of this cell.
- **Heat of dissolved iron is left out.** Melt that flows into hotter rock dissolves more of the solid iron there, 3 % of its mass between 1313 and 1363 K.
  The model does not take the heat of fusion for this iron.
- **Pressure is left out.** The phase diagram holds at 1 bar, and the centre of a body with 100 km radius has about 0.02 GPa.

### Interaction with Dry Porous Sintering

When the dry cold-pressing and hot-sintering porosity model is active ([Porosity: Cold Pressing & Hot Sintering](porosity_sintering.md)), open void space lowers bulk density and thermal conductivity and blocks liquid iron migration until hot sintering closes dry pores below 0.1 % porosity ([Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering); [Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
Because sintering activates around 700 K, well below the start of metal melting, pressurized interior shells sinter shut before iron melts, while cold porous outer crusts hold their unmelted metal locked in place.

Under `porosity.model = :henke2012`, `validate_config` requires that `porosity.T_sinter` and the start temperature of the rock (`materials.tkm0[1:2]`) lie below the start of metal melting, and metal stays in place where $\phi_d \ge 10^{-3}$.

**Known limit.** With the dry pores of the model of [Henke et al. (2012)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) the outer radius of the body stays fixed.
When pores close, each marker therefore gains silicate and metal in proportion to $1 - \phi_d$, so the body gains mass.
The share of metal in the solid stays the same.

**Where this is checked.** [Iron and FeS in the Rock](../validation/rock_mix.md), [Core Formation](../validation/core_formation.md), `test/test_rock_mix.jl`, `test/test_rock_mix_core.jl`, `test/test_core_formation.jl`, and `test/test_porosity_henke.jl`.

---

## Segregation Regimes

### Porous Percolation Through Solid Silicate

How can liquid iron drain through a solid silicate framework despite high interfacial surface tension?
Non-wetting dihedral angles above $60^\circ$ pinch small melt pockets off at grain corners until molten metal exceeds a 5 % interconnected percolation threshold ([Yoshino et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
Above that connectivity threshold, buoyancy drives slow interstitial Darcy percolation down the local gravity vector:

$$v_\mathrm{perc} = \frac{k_\mathrm{metal}(\phi_m)}{\phi_m\eta_\mathrm{metal}}\Delta\rho\,g$$

Here $k_\mathrm{metal}(\phi_m)$ is the modified Kozeny-Carman metal permeability above the percolation threshold, $\eta_\mathrm{metal}$ is liquid iron viscosity ($10^{-2}\;\text{Pa}\cdot\text{s}$), and $\Delta\rho$ is the metal-silicate density contrast.
Percolation starts above `phi_crit_perc` (5 % molten metal by volume) and stops at or below the same threshold.
The lower limit `phi_residual` (2 %) bounds the amount a cell can release in one substep.
It does not let percolation continue from 5 % down to 2 %.
When percolation and droplet settling both operate, this limit decreases as the silicate melts.
At 45 % silicate melt the default limit is 1 %, so a cell with 0.5 % molten metal releases none.

### Hindered Stokes Droplet Settling in Magma Oceans

Once silicate melting passes the 40 % crystal disaggregation threshold, the solid matrix breaks apart into a low-viscosity magma suspension ([Roscoe, 1952](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Solomatov, 2015](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
Liquid iron breaks up into centimeter- to decimeter-scale droplets set by a capillary balance between buoyancy and metal-silicate surface tension (clamped between 0.2 mm and 10 cm diameter; [Stevenson, 1990](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Rubie et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Deguen et al., 2011](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Deguen et al., 2014](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
Those droplets settle quickly toward the center at hindered Stokes terminal speed, slowing smoothly as metal packing approaches the 65 % close-packed core ceiling ([Richardson and Zaki, 1954](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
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

Because hindered droplet flux rises at low metal fractions and falls again as droplets crowd toward close packing, metal segregation waves steepen into shocks and reverse wave speed inside pooling cores.
An explicit finite-volume Godunov subcycler advances metal segregation along radial gravity under a characteristic wave-speed time-step bound, enforces maximum core packing (65 % metal volume), and drives an upward counterflow of silicate with the same dry volume.
The markers count with the volume of their dry solid, and the silicate carries its bound water.
Single segregation steps conserve 3-D spherical iron inventory to better than $10^{-12}$, and full multi-step differentiation runs conserve iron to within $2\times 10^{-6}$.

### Gravitational Heating and Counterflow Sensible Heat

As dense liquid iron sinks and lighter silicate rises to replace it, lost gravitational potential energy dissipates locally into viscous frictional heat ([Monteux et al., 2009](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)):

$$Q_\mathrm{diss} = \Delta\rho\,g\,J_\mathrm{realized}$$

Here $Q_\mathrm{diss}$ is the volumetric heating rate in $\text{W/m}^3$ and $J_\mathrm{realized}$ is the realized volumetric metal flux across each cell face in m/s.
Simultaneously, equal-volume metal-silicate counterflow exchanges sensible heat between donor and receiver cells without generating artificial heat once the core packs shut.
Body-averaged gravitational warming scales with the square of planetesimal radius, rising from under 0.1 K on 50 km bodies to roughly 10 K on 500 km embryos.

!!! details "Characteristic CFL bound, counterflow enthalpy exchange, and known limit"
    In `apply_metal_segregation!`, characteristic wave speed $v_\mathrm{char} = \max(v_\mathrm{seg}, |\partial q/\partial\phi_m|)$ sets $\Delta t_\mathrm{cfl} = \texttt{cfl\_settling}\cdot\min(\Delta x, \Delta y)/\max v_\mathrm{char}$ (`cfl_settling = 0.5`, `max_subcycles = 2000`) with marker weights that hold the volume of the dry solid of a sphere ($2r_m$ times the solid share in 3-D) and single-step iron conservation $< 10^{-12}$.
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
Once the core cools below the eutectic temperature, dissolved light elements crystallize stoichiometrically into troilite, schreibersite, nitrides, cohenite, and graphite for comparison against magmatic iron meteorites (IIAB, IIIAB, IVA, IVB) and primitive IAB irons and related winonaite achondrites ([Scott, 1972](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Benedix et al., 1998](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Chabot and Drake, 1999](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Benedix et al., 2000](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); see [Redox, Partitioning & Mineralogy](redox_partitioning_mineralogy.md)).

!!! details "Dynamic saturation ceiling formulas, mass balance, and core integration"
    With `dynamic_saturation_caps = true` (default), `equilibrate_metal_silicate_volatiles!` caps carbon via $\ln C_{\mathrm{C,sat,wt}\%} = -33.59 - 2726/T - 38.7 P/T + 7.51\ln(100[1 - w_{\mathrm{S}}]) + 0.48\ln(100[1 - w_{\mathrm{Ni}}]) + 5.5\ln(1 - w_{\mathrm{Si}})$ (clamped to $[500, 10^5]\;\text{ppmw}$) and nitrogen via $C_{\mathrm{N,sat,wt}\%} = (1.23 P^{0.88} + \exp[1120/(T - 273.15) - 2.2])(1 - w_{\mathrm{S}})^{1.5}$ ($P \ge 10^{-3}\;\text{GPa}$, $T - 273.15 \in [600, 5000]\;{}^{\circ}\text{C}$, clamped to $[500, 2\times 10^5]\;\text{ppmw}$; fixed C and N caps $7\times 10^4$ and $4\times 10^4\;\text{ppmw}$ when `false`, while S and H caps $3.65\times 10^5$ and $10^4\;\text{ppmw}$ apply in both modes).

    Mass exchange $\Delta C_{i,\mathrm{sil}} = -\Delta C_{i,\mathrm{met}}(m_\mathrm{met}/m_\mathrm{sil})$ relaxes at `metal_partition.equilibration_rate`, donor fluxes advect $F_k = F_\mathrm{fe} X_{\mathrm{fe},k,\mathrm{donor}}$ (`dynamic_sulfur_density = true` updates $w_S \in [0, 0.40]$), and `compute_core_volatile_budgets` integrates 3-D volumes $V_m = A_m(2r_m)$ over $X_{\mathrm{fe,bulk},m} \ge \texttt{phi\_core\_threshold}$ (`0.40`) to update `state.accumulators.rcore` $= (3V_\mathrm{core}/4\pi)^{1/3}$.
    The volatile masses count the silicate and the metal of each marker without its pores and its bound water, also in rock without metal, while $V_\mathrm{core}$ counts whole markers with their pores.

**Where this is checked.** [Core Formation](../validation/core_formation.md), [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md), `test/test_core_volatile_partitioning.jl`, and `test/test_normative_accessory_minerals.jl`.
