# Volatile Solubility & Cold Venting

Planetesimals inherit volatile elements from two protoplanetary disk reservoirs: cryogenic multi-snowline ices and refractory carbonaceous and sulfidic solids inside the water snowline.
Dissolved ammonia lowers the pore-ice melting point to as low as $176\;\text{K}$, so ammoniated brines melt first as $^{26}\mathrm{Al}$ and $^{60}\mathrm{Fe}$ warm the interior.
At higher temperatures, organic pyrolysis releases C-N-H fluids, and pressurized pore water vents through cold lids before global silicate melting begins.

This chapter covers four physical stages:
- Primordial ice mixtures and refractory organic pyrolysis (`src/physics/volatile_mixtures.jl`).
- Multi-species H, C, N, and S silicate melt solubility and gas speciation (`src/physics/solubility_speciation.jl`).
- Solid retention floors in nominally anhydrous minerals (NAMs).
- Cold-lid Darcy and hydrofracture surface venting (`src/physics/disk_venting.jl`, `src/numerics/thermal.jl`).

Magma-ocean degassing, 1-D radiative atmospheres, and escape appear in [Atmospheres, Degassing & Escape](atmospheric_coupling_and_escape.md).
Serpentine dehydration fluid sources (`DQPF`, $\Delta t_\mathrm{rxn}$) appear in [Ice, Hydration & Hydrothermal Flow](hydration_and_hydrothermal.md).

---

## Primordial Ice Mixtures, Ammonia Depression, and Refractory Pyrolysis

### Multi-Snowline Ices and Ammonia-Water Pore-Fluid Rheology

Why can aqueous alteration begin nearly $100\;\text{K}$ below the pure-water freezing point in outer-disk planetesimals?
Dissolved ammonia ($\mathrm{NH_3}$) depresses the water-ice liquidus linearly down to the ammonia-dihydrate eutectic floor at $176.0\;\text{K}$ near composition fraction $X_{\mathrm{NH_3}} = 0.33$ ([Croft et al., 1988](../reference/bibliography.md#Volatile-Mixtures-and-Refractory-Elements); [Hogenboom et al., 1997](../reference/bibliography.md#Volatile-Mixtures-and-Refractory-Elements)).
Subfreezing pore brines therefore stay liquid and mobile inside cold outer shells.

When `volatile_mixture.active = true` (default `false`), `evaluate_disk_volatile_condensation` (`src/accretion.jl`) populates the six-element H-C-N-S-P-O (`hcnspo`) ice arrays `X_ice_*_m` on rock markers (`tm < 3`).
Species $i$ condenses wherever disk temperature satisfies $T_\mathrm{disk} \le T_{\mathrm{cond},i}\,p_\mathrm{factor}$, with pressure shift $p_\mathrm{factor} = \max(0.01, 1 + \alpha_P\ln(\max(P_\mathrm{disk}, 10^{-8})/P_\mathrm{ref}))$ (`alpha_P = 0.0` at `P_ref = 1.0 Pa`).
Default 1-Pa condensation temperatures are $\mathrm{H_2O}$ ($160\;\text{K}$), $\mathrm{NH_3}$ ($135\;\text{K}$), $\mathrm{CO_2}$ and $\mathrm{H_2S}$ ($75\;\text{K}$), $\mathrm{CH_4}$ ($45\;\text{K}$), $\mathrm{PH_3}$ ($40\;\text{K}$), $\mathrm{CO}$ ($25\;\text{K}$), and $\mathrm{N_2}$ ($18\;\text{K}$; ice shares in [Configuration Schema](../reference/config_schema.md#volatile_mixture)).
The $160\;\text{K}$ threshold sets pebble-ice condensation (`accretion.T_snowline_cond`), whereas `compute_snowline_radius` tracks midplane ice sublimation at $T_\mathrm{sub} = 170\;\text{K}$ ([Protoplanetary Disk Evolution](disk_temperature_evolution.md)).

For pore-fluid ammonia mass or mole composition fraction $X_{\mathrm{NH_3}} \in [0, 1]$ and solute fraction $X_\mathrm{solute} \in [0, 1]$, `compute_mixture_freezing_point` and `compute_mixture_fluid_density` evaluate:

$$T_\mathrm{freeze} = \max\!\left(T_\mathrm{pure} - \lambda_{\mathrm{NH_3}} X_{\mathrm{NH_3}} - \lambda_\mathrm{solute} X_\mathrm{solute},\,\max(T_\mathrm{eutectic}, T_\mathrm{floor})\right)$$

$$\rho_\mathrm{fluid}(T, P, X_{\mathrm{NH_3}}) = \rho_0\left[1 - \alpha_\mathrm{th}(T - T_\mathrm{ref}) + \beta_P(P - P_\mathrm{ref})\right]\left(1 - c_{\mathrm{NH_3}} X_{\mathrm{NH_3}}\right)$$

Defaults are $T_\mathrm{pure} = 273.15\;\text{K}$, $T_\mathrm{eutectic} = T_\mathrm{floor} = 176.0\;\text{K}$, $\lambda_{\mathrm{NH_3}} = (273.15 - 176.0)/0.33 \approx 294.39\;\text{K}$, and $\lambda_\mathrm{solute} = 50.0\;\text{K}$.
At $X_{\mathrm{NH_3}} = 0.05$ and $X_\mathrm{solute} = 0$, the pore fluid freezes at $T_\mathrm{freeze} = 258.43\;\text{K}$.
Reference fluid parameters are $\rho_0 = 1000\;\text{kg/m}^3$ at $T_\mathrm{ref} = 293.15\;\text{K}$ and $P_\mathrm{ref} = 10^5\;\text{Pa}$, $\alpha_\mathrm{th} = 2\times 10^{-4}\;\text{K}^{-1}$, $\beta_P = 4\times 10^{-10}\;\text{Pa}^{-1}$, and $c_{\mathrm{NH_3}} = 0.25$.
The helper `compute_mixture_fluid_viscosity` returns $\eta_\mathrm{ice} = 10^{12}\;\text{Pa}\cdot\text{s}$ below $T_\mathrm{freeze}$ and $\eta_0\exp[(E_\mathrm{act}/R_\mathrm{gas})(T^{-1} - T_\mathrm{ref}^{-1})]$ above it ($\eta_0 = 10^{-3}\;\text{Pa}\cdot\text{s}$, $E_\mathrm{act} = 15\;\text{kJ/mol}$, giving $2.89\times 10^{-3}\;\text{Pa}\cdot\text{s}$ at $250\;\text{K}$ and $X_{\mathrm{NH_3}} = 0.20$).

**Where this is checked.** `test/test_volatile_mixtures.jl` and [Volatile Mixtures](../reference/benchmarks/volatile_mixtures.md).

### Refractory Dust Delivery and Insoluble Organic Matter Pyrolysis

Refractory dust delivers carbon, sulfur, nitrogen, and phosphorus at all disk radii inside volatile snowlines.
With `refractory.active = true` (default `false`), markers initialize `X_refr_*_m` from chondritic refractory fractions: `f_refr_C = 0.60` ([Bergin et al., 2026](../reference/bibliography.md#Volatile-Mixtures-and-Refractory-Elements)), `f_refr_S = 0.89` ([Kama et al., 2019](../reference/bibliography.md#Volatile-Mixtures-and-Refractory-Elements)), `f_refr_N = 0.10` and `f_refr_H = 0.05` ([Alexander et al., 2012](../reference/bibliography.md#Volatile-Mixtures-and-Refractory-Elements)), and `f_refr_P = 0.98` ([Pasek, 2008](../reference/bibliography.md#Volatile-Mixtures-and-Refractory-Elements)).

Equilibrium pyrolysis (`evaluate_refractory_pyrolysis`) decomposes refractory C and N linearly above `T_pyrolysis_C = 600.0 K` via $\xi_\mathrm{pyro}(T) = \min(0.80, (T - 600)/250)$.
Fraction $f_\mathrm{graphite} = 0.60$ of reacted carbon stays as solid graphite while $1 - f_\mathrm{graphite}$ enters gas, and structural H dehydrates above `T_dehydrate_H = 750.0 K` over $100\;\text{K}$.
When `refractory.kinetics_active = true` (default `false`, evaluated above cutoff `T_pyro_min = 300.0 K`), `step_refractory_pyrolysis_kinetic` integrates first-order Arrhenius decay $X_{k,\mathrm{rem}} = X_k \exp(-k_k \Delta t)$ with $k_k = A_k \exp(-E_{a,k}/(R_\mathrm{gas}T))$.
Default parameters are $A_\mathrm{C} = A_\mathrm{N} = A_\mathrm{H} = 10^{14}\;\text{s}^{-1}$, $E_{a,\mathrm{C}} = E_{a,\mathrm{N}} = 200\;\text{kJ/mol}$, and $E_{a,\mathrm{H}} = 180\;\text{kJ/mol}$ (zeroed for $E_{a,k}/(R_\mathrm{gas}T) > 700$).
Endothermic pyrolysis enthalpy $\Delta H_\mathrm{pyro} = -(\Delta C\,\Delta h_\mathrm{C} + \Delta N\,\Delta h_\mathrm{N} + \Delta H\,\Delta h_\mathrm{H}) \le 0$ (`dh_pyro_* = 5.0e5 J/kg`) interpolates onto nodal `DHP`.

**Where this is checked.** `test/test_volatile_mixtures.jl` and [Volatile Mixtures](../reference/benchmarks/volatile_mixtures.md).

---

## Multi-Species H-C-N-S Melt Solubility and Gas Equilibria

### Water, Molecular Hydrogen, and Carbon Solubility Laws

Silicate partial melting partitions volatiles between melt and gas according to pressure and oxygen fugacity $f_{\mathrm{O}_2}$ in $\text{bar}$.
Here $\Delta\mathrm{IW}$ is the $\log_{10}$ offset from Iron-Wüstite ([Redox, Partitioning & Mineralogy](redox_partitioning_mineralogy.md)), fixed at `volatiles.fO2_delta_IW = -1.0` when `redox.active = false` (`volatiles.active = false` by default).
Four `volatiles.water_law` options set dissolved melt water $w_\mathrm{melt}^{\mathrm{H_2O}}$ in $\text{wt}\%$ from fluid pressure $P_f$ in $\text{Pa}$ ($P_\mathrm{bar} = 10^{-5}\max(0, P_f)$, $P_\mathrm{MPa} = 10^{-6}\max(0, P_f)$):
- `:burnham_dixon` (default; [Burnham, 1979](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Dixon et al., 1995](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)): $A_s\sqrt{P_\mathrm{MPa}}$ with `water_solubility_coeff` $= A_s = 0.40\;\text{wt}\%/\text{MPa}^{1/2}$.
- `:sossi_peridotite` ([Sossi et al., 2023](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)): $524.0\sqrt{P_\mathrm{bar}}\times 10^{-4}\;\text{wt}\%$.
- `:basalt_dixon` ([Dixon et al., 1995](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)): $965.0\sqrt{P_\mathrm{bar}}\times 10^{-4}\;\text{wt}\%$.
- `:newcombe_lunar` ([Newcombe et al., 2017](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)): $683.0\sqrt{P_\mathrm{bar}}\times 10^{-4}\;\text{wt}\%$.

Reduced molecular hydrogen (`compute_h2_solubility_melt`) follows `:hirschmann2012` ($\log_{10} X_{\mathrm{H_2}} = 1.1008 + 0.5241\log_{10} p_{\mathrm{H_2},\mathrm{bar}}$; [Hirschmann et al., 2012](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)) or `:gaillard2003` ($X_{\mathrm{H_2}} = 0.163\,p_{\mathrm{H_2},\mathrm{bar}}^{1.252}\;\text{ppmw}$; [Gaillard et al., 2003](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).
When `volatiles.carbon_active = true` (default `false`), `compute_carbon_solubility_melt` sums elemental carbon $X_\mathrm{C} = X_\mathrm{CO}(M_\mathrm{C}/M_\mathrm{CO}) + X_{\mathrm{CH_4}}(M_\mathrm{C}/M_{\mathrm{CH_4}}) + X_{\mathrm{CO_2}}(M_\mathrm{C}/M_{\mathrm{CO_2}})$ in $\text{ppmw}$ from:
- **Carbon monoxide (`co_law`).** Default `:armstrong2015` ($\log_{10} X_\mathrm{CO} = -0.738 + 0.876\log_{10} p_{\mathrm{CO,bar}} - 5.44\times 10^{-5} P_\mathrm{tot,bar}$; [Armstrong et al., 2015](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)) or `:yoshioka2019_morb` ($10^4(M_\mathrm{CO}/M_\mathrm{C})\cdot 10^{-5.20 + 0.80\log_{10} p_{\mathrm{CO,bar}}}$; [Yoshioka et al., 2019](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).
- **Methane (`:ardia2013`) and carbonate (`:dixon1995`).** $X_{\mathrm{CH_4}} = p_{\mathrm{CH_4,GPa}}\exp(4.93 - 1.93 P_\mathrm{tot,GPa})$ ([Ardia et al., 2013](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)) and $x_{\mathrm{CO_2}} = 3.8\times 10^{-7} p_{\mathrm{CO_2,bar}}\exp[-23.0(p_{\mathrm{CO_2,bar}} - 1)/(83.15 T)]$ with $X_{\mathrm{CO_2}} = 10^4\cdot 4400 x_{\mathrm{CO_2}}/(36.6 - 44 x_{\mathrm{CO_2}})$ ([Dixon et al., 1995](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).

With `volatiles.graphite_saturation = true` (default), `compute_graphite_saturation_fugacity` caps $p_\mathrm{CO}$ and $p_{\mathrm{CO_2}}$ at unit graphite activity ($\log_{10} f_\mathrm{CO}^{\max} = 5785/T + 4.545 + 0.5\log_{10} f_{\mathrm{O}_2}$, $\log_{10} f_{\mathrm{CO_2}}^{\max} = 20590/T - 0.043 + \log_{10} f_{\mathrm{O}_2}$; [French, 1966](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation); [Holloway et al., 1992](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)).

**Where this is checked.** `test/test_volatile_solubility.jl`, `test/test_volatile_solubility_hcns.jl`, and [H-C-N-S Solubility](../reference/benchmarks/hcns_solubility.md).

### Nitrogen, Sulfur Saturation, and CHNOS Gas Speciation

Nitrogen dissolves physically as molecular $\mathrm{N_2}$ and chemically as reduced nitride $\mathrm{N^{3-}}$.
The option `nitrogen_law = :dasgupta2022` (default in `[volatiles]`; [Dasgupta et al., 2022](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)) sums $w_\mathrm{phys}^\mathrm{N} = p_{\mathrm{N_2,GPa}}\exp(4.67 + 7.11 x_{\mathrm{SiO_2}} - 13.06 x_{\mathrm{Al_2O_3}} - 120.67 x_{\mathrm{TiO_2}})$ and $w_\mathrm{chem}^\mathrm{N} = \sqrt{p_{\mathrm{N_2,GPa}}}\exp(5908\sqrt{P_\mathrm{tot,GPa}}/T - 1.6\Delta\mathrm{IW})$.
The option `:libourel2003` (default in `[magma_degassing]`; [Libourel et al., 2003](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)) evaluates $K_h f_{\mathrm{N_2}} + 10^4 C_\mathrm{nitride}\sqrt{f_{\mathrm{N_2}}}\,10^{-0.75\Delta\mathrm{IW}}$, raising nitride uptake $31.62$-fold per $2$-unit drop in $\Delta\mathrm{IW}$ (marker decompression reads `volatiles.nitrogen_henry_coeff = 0.40 ppm/bar` and `nitrogen_nitride_capacity = 1e-3 wt%/bar^0.5`, whereas `[magma_degassing]` holds those baseline constants fixed).
Metamorphic organic-N devolatilization (`compute_organic_nitrogen_yield`) follows $y(T) = [1 + \exp(-(T - 550)/50)]^{-1}$.

When `volatiles.sulfur_active = true` (default `false`), `:boulliung2023` ([Boulliung and Wood, 2022](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Boulliung and Wood, 2023](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)) evaluates $\log_{10} C_{\mathrm{S^{2-}}} = 0.225 - \mathcal{S}_\mathrm{melt}/T$ ($\mathcal{S}_\mathrm{melt} = 8045.75, 8921.09, 7842.5\;\text{K}$ for `:basalt`, `:andesite`, `:trachybasalt`, giving $S_\mathrm{ppmw} = 10^4 C_{\mathrm{S^{2-}}}\sqrt{p_{\mathrm{S_2,bar}}/f_{\mathrm{O}_2}}$, plus optional `include_sulfate = true`).
The option `:gaillard2022` (implementing [Gaillard et al., 2021](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)) evaluates $\ln S_\mathrm{ppmw} = 13.8426 - 26476/T + 0.124 x_\mathrm{FeO} + 0.5\ln(p_{\mathrm{S_2,bar}}/f_{\mathrm{O}_2})$.
With `scss_active = true` (default), dissolved sulfur caps at the Sulfur Content at Sulfide Saturation (SCSS).
Default `scss_law = :smythe2017` evaluates $\ln\mathrm{SCSS} = 7.50 - 4500/T + 0.90\ln\max(0.1, x_\mathrm{FeO}) - 2.5\times 10^{-4} P_\mathrm{tot,bar}/T$, while `:oneill2002` omits the pressure term ([O'Neill and Mavrogenes, 2002](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Smythe et al., 2017](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).

In the gas phase, `solve_chnos_speciation` equilibrates ten species ($\mathrm{H_2, H_2O, CO, CO_2, CH_4, N_2, NH_3, H_2S, S_2, SO_2}$, in $\text{bar}$) using [Holloway (1987)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation), [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation), and [Robie and Hemingway (1995)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation): $\log_{10} K_{\mathrm{H_2O}} = 12760/T - 2.84$, $\log_{10} K_{\mathrm{CO_2}} = 14800/T - 4.58$, $\log_{10} K_{\mathrm{SO_2}} = 18800/T - 3.80$, $\log_{10} K_{\mathrm{CH_4}} = 11500/T - 12.0$, $\log_{10} K_{\mathrm{NH_3}} = 2800/T - 5.80$, and $\log_{10} K_{\mathrm{H_2S}} = 4800/T - 2.50$.

**Where this is checked.** `test/test_volatile_solubility_hcns.jl`, [H-C-N-S Solubility](../reference/benchmarks/hcns_solubility.md), and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Zero-dimensional-solubility,-graphite-saturation,-and-crossover-escape).

---

## Solid Retention Floors and Decompression Exsolution

Pressure-driven melt solubility vanishes as $P_f \to 0$, yet crystalline olivine and pyroxene retain trace volatiles in lattice defects under vacuum ([Hirschmann et al., 2006](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Shcheka et al., 2006](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Li et al., 2013](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Peslier et al., 2017](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Hirschmann, 2018](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).
Enabling `retention.active = true` (default `false`) sets species floor $C_\mathrm{ret}$ (`50, 50, 5, 100 ppmw` for $\mathrm{H_2O, C, N, S}$, `T_solidus_ref = 1400.0 K`, `dT_retention = 200.0 K`):
- `:nams_exponential` (default): $C_\mathrm{ret}(T) = C_\mathrm{floor}$ for $T \le T_\mathrm{solidus,ref}$ and $C_\mathrm{floor}\exp[-(T - T_\mathrm{solidus,ref})/\Delta T_\mathrm{ret}]$ above it.
- `:linear_melt_blend`: $C_\mathrm{ret}(F_m) = C_\mathrm{floor}\max(0, 1 - F_m)$.
- `:constant_floor`: $C_\mathrm{ret} = C_\mathrm{floor}$.

For $C_\mathrm{bulk} \ge C_\mathrm{ret}$, mobile $C_\mathrm{mob} = C_\mathrm{bulk} - C_\mathrm{ret}$ splits into retained plus dissolved $C_\mathrm{sol} = C_\mathrm{ret} + \min(C_\mathrm{mob}, S_\mathrm{eq})$ and exsolved $C_\mathrm{exs} = \max(0, C_\mathrm{mob} - S_\mathrm{eq})$, satisfying $C_\mathrm{sol} + C_\mathrm{exs} = C_\mathrm{bulk}$ and $C_\mathrm{sol}(P \to 0) \to C_\mathrm{ret}$.
For $C_\mathrm{bulk} < C_\mathrm{ret}$, the code skips exsolution and leaves the sub-floor concentration unchanged ($C_\mathrm{exs} = 0$).
When exsolution feeds aqueous porosity (`magma_degassing.active = false`), only $\mathrm{H_2O}$ enters $\phi_m$ (weighted by silicate fraction $1 - X_{\mathrm{fe,bulk},m}$), scaled by $\Delta\phi_\mathrm{avail}/\Delta\phi_\mathrm{req}$ if required $\Delta\phi_\mathrm{req}$ exceeds $\max(0, \phi_{\max} - \phi_m)$.

**Where this is checked.** `test/test_volatile_retention.jl` and [Volatile Retention](../reference/benchmarks/volatile_retention.md).

---

## Cold Surface Venting, Cryogenic Sealing, and Source Speciation

### Boundary Pressure Drainage, Cryogenic Sealing, and Cold-Trap Pressure

Outward pore-water flow in chondrite parent bodies drains overpressured fluid toward the low-pressure planetary surface ([Young et al., 1999](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
When `venting.active = true` (default `false`), boundary flux proportional to excess pore pressure $P_f - P_\mathrm{vent}$ acts continuously under `venting.mode = :darcy_sink` (default).
Under `:hydrofracture_gated`, episodic venting opens only where Terzaghi effective pressure $P_\mathrm{eff} = P_t - P_f$ (total pressure $P_t$ minus fluid pressure $P_f$, in $\text{Pa}$) drops below negative rock tensile strength $-\sigma_t$ ([Fu and Elkins-Tanton, 2014](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Manga and Wang, 2007](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Neveu et al., 2015](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

With `venting.ice_sealing = true` (default `false`), subfreezing temperatures $T < T_\mathrm{freeze}$ (`273.15 K`, `dt_seal = 10.0 K`, floor ratio $r_{\min} = 10^{-6}$) reduce boundary permeability $k_v$ (`1e-11 m^2`) to $k_\mathrm{eff}(T) = k_v[(1 - r_{\min})\exp(-(T_\mathrm{freeze} - T)/\Delta T_\mathrm{seal}) + r_{\min}]$, unless hydrofracturing overrides it.
At a rock-air face of grid spacing $\Delta$, conductance $C_\mathrm{face} = (k_\mathrm{face}/(\eta_f \Delta^2))\,c_\mathrm{factor}\,m_F$ combines conductance multiplier $c_\mathrm{factor}$ (`venting.conductance_factor = 1.0`) and dimensionless spherical face area weight $m_F$.
Single-step pore cap $\theta = \min(1, \max(0, \phi - \phi_{\min})/(\Delta t\,S_{\mathrm{darcy,tot}}))$, normalized by total cell Darcy outflow rate $S_{\mathrm{darcy,tot}}$, sets volumetric sink rate $S_\mathrm{vent}$ in $\text{s}^{-1}$:

$$S_\mathrm{vent} = \theta\max\!\left(0,\,C_\mathrm{face}(P_f - P_\mathrm{vent})\right), \qquad P_\mathrm{vent} = \max\!\left(P_\mathrm{amb},\,\min\!\left(P_\mathrm{sat}(\text{species}, T_\mathrm{surf}),\,P_\mathrm{triple}(\text{species})\right)\right)$$

For water (`venting.species = :H2O`), $P_\mathrm{sat}$ uses Clausius-Clapeyron ice sublimation below the triple point ($T_0 = 273.16\;\text{K}$, $P_0 = 611.66\;\text{Pa}$, $L_\mathrm{sub} = 2.83\times 10^6\;\text{J/kg}$, $R_v = 461.5\;\text{J/(kg}\cdot\text{K)}$) and [Buck (1981)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) above it.
The helper `compute_venting_pressure` caps cold-trap back-pressure at $\max(P_\mathrm{amb}, P_\mathrm{triple})$, and returns $P_\mathrm{amb}$ for supercritical hyper-volatiles ($\mathrm{H_2, N_2, CO, CH_4}$).

**Where this is checked.** `test/test_venting_thermodynamics.jl`, `test/test_venting_darcy_sink.jl`, `test/test_hydrofracture_venting.jl`, [Cold Surface Venting](../reference/benchmarks/cold_surface_venting.md), and [Hydrofracture Venting](../reference/benchmarks/hydrofracture_venting.md).

### Porosity Drainage, Sublimation Cooling, and Unified Source Speciation

Each venting step combines pore-water drainage, sublimation cooling, and mobile mineral volatile extraction without double-counting water.
Rock markers (`tm < 3`) update porosity by $\phi_m(t+\Delta t) = \max(\phi_{\min}, \phi_m(t) - S_\mathrm{vent}(\mathbf{x}_m)\Delta t)$, while `venting.latent_cooling = true` (default) adds cooling $Q_\mathrm{lat} = -L_\mathrm{sub}\rho_f S_\mathrm{vent} \le 0$ in $\text{W/m}^3$.
In 3-D runs, `advance_marker_thermo_porosity_venting!` weights drained pore water by $w_{\mathrm{3D},m} = 2r_m$ into `M_vent_total` in $\text{kg}$, whereas standalone `sink_vented_marker_porosity!` integrates 2-D area $A_m$ in $\text{kg/m}$.

With `retention.venting_drainage_active = true` (`chi_vent = 1.0`), mobile dissolved volatiles and pyrolysis gases (`nCO_m`, `nCO2_m`, `nCH4_m`) decay via $C_\mathrm{mob}(t+\Delta t) = C_\mathrm{mob}(t)\exp(-S_\mathrm{vent}\chi_\mathrm{vent}\Delta t)$.
Drained mineral water adds to pore drainage as $m_{\mathrm{H_2O}} = m_\mathrm{pore} + m_\mathrm{mineral}$.
When `volatiles.speciation_active = true` (default `false`), `speciate_vented_volatiles` equilibrates vented $(M_\mathrm{H}, M_\mathrm{C}, M_\mathrm{N}, M_\mathrm{S}, M_\mathrm{O})$ at $(P_\mathrm{surf}, T_\mathrm{surf}, \Delta\mathrm{IW})$, stores precipitated graphite on `markers.groups.redox.nC_graphite_m` (or `markers.groups.volatiles.X_graphite_m`), and passes rock-to-gas oxygen removal $\Delta O_\mathrm{buffer} > 0$ to `apply_buffer_oxygen!`.

**Where this is checked.** `test/test_venting_integration.jl` and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Formation-time-retention-and-dehydration-sweeps,-and-body-radius-escape).
