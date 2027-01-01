# Volatile Solubility & Cold Venting

Planetesimals inherit volatile elements from two protoplanetary disk reservoirs: cryogenic ices beyond outer snowlines and refractory carbon- and sulfur-bearing solids inside the water snowline.
Dissolved ammonia lowers the freezing point of pore ice down to 176 K, so ammoniated brines melt first as short-lived $^{26}\mathrm{Al}$ and $^{60}\mathrm{Fe}$ warm the interior.
At higher temperatures, organic matter decomposes into carbon- and nitrogen-bearing fluids, and overpressured pore water vents through cold outer shells long before silicates begin to melt.

This chapter follows volatile transport from cold dust to magma-free outgassing in four steps:
- Primordial ice condensation, ammonia freezing-point depression, and organic pyrolysis.
- Hydrogen, carbon, nitrogen, and sulfur solubility in silicate melt and gas-phase equilibrium.
- Trace volatile retention in solid minerals during decompression.
- Cold-lid Darcy drainage, ice sealing, and hydrofracture surface venting.

Magma-ocean degassing, 1-D radiative atmospheres, and escape to space appear in [Atmospheres, Degassing & Escape](atmospheric_coupling_and_escape.md).
Serpentine hydration and dehydration reactions appear in [Ice, Hydration & Hydrothermal Flow](hydration_and_hydrothermal.md), and all parameter defaults appear in [Configuration Schema](../reference/config_schema.md#volatiles).

---

## Primordial Ice Mixtures and Refractory Pyrolysis

### Multi-Snowline Ice Condensation

During accretion in the protoplanetary disk, each volatile species condenses onto incoming solids wherever the local disk temperature falls below its snowline threshold ([Protoplanetary Disk Evolution](disk_temperature_evolution.md)).
Water condenses first in the inner disk, ammonia and carbon dioxide condense at intermediate radii, and hyper-volatile carbon monoxide and nitrogen condense only in the cold outer disk.

| Condensed ice species | 1 Pa threshold | Physical role in the accreted body |
|:---|:---|:---|
| Water ($\mathrm{H_2O}$) | 160 K | Primary aqueous pore fluid (disk midplane sublimation tracked at 170 K) |
| Ammonia ($\mathrm{NH_3}$) | 135 K | Depresses pore-fluid freezing down to 176.0 K and lowers brine density |
| Carbon dioxide, hydrogen sulfide ($\mathrm{CO_2}$, $\mathrm{H_2S}$) | 75 K | Oxidized carbon and reduced sulfur ice carriers |
| Methane, phosphine ($\mathrm{CH_4}$, $\mathrm{PH_3}$) | 45 K, 40 K | Reduced carbon and volatile phosphorus carriers |
| Carbon monoxide, nitrogen ($\mathrm{CO}$, $\mathrm{N_2}$) | 25 K, 18 K | Cryogenic outer-disk hyper-volatile ices |

!!! details "Pressure-shifted condensation thresholds and marker arrays"
    With `volatile_mixture.active = true`, each initial rock marker receives all 8 ice fractions from the [configuration](../reference/config_schema.md#volatile_mixture).
    For rock added by accretion, `evaluate_disk_volatile_condensation` tests each species against the local disk conditions.
    New rock receives the configured fraction if the species condenses and zero otherwise.
    This calculation leaves the ice on existing markers unchanged.
    Disk pressure shifts each threshold to $T_{\mathrm{cond},i}\,p_\mathrm{factor}$ with $p_\mathrm{factor} = \max(0.01, 1 + \alpha_P\ln(\max(P_\mathrm{disk}, 10^{-8})/P_\mathrm{ref}))$ (`alpha_P = 0.0` at `P_ref = 1.0 Pa`), while `accretion.T_snowline_cond = 160.0 K` sets pebble hydration and `compute_snowline_radius` tracks midplane sublimation at $T_\mathrm{sub} = 170\;\text{K}$.

### Ammonia-Water Freezing Depression and Brine Rheology

Why can aqueous alteration start nearly 100 K below the pure-water freezing point in outer-disk planetesimals?
Dissolved ammonia depresses the water-ice freezing curve down to an ammonia-dihydrate eutectic at 176.0 K near a 0.33 ammonia fraction ([Croft et al., 1988](../reference/bibliography.md#Volatile-Mixtures-and-Refractory-Elements); [Hogenboom et al., 1997](../reference/bibliography.md#Volatile-Mixtures-and-Refractory-Elements)).
Inside rock pores, the standalone ammonia-solute helper lowers the freezing temperature linearly with concentration until the mixture reaches that eutectic floor (for the 2-D solver's curved saline-brine liquidus, see [Saline-Brine Freezing-Point Depression](hydration_and_hydrothermal.md#Saline-Brine-Freezing-Point-Depression-and-Alkaline-Pore-Fluids)):

$$T_\mathrm{freeze} = \max\!\left(T_\mathrm{pure} - \lambda_{\mathrm{NH_3}} X_{\mathrm{NH_3}} - \lambda_\mathrm{solute} X_\mathrm{solute},\; T_\mathrm{eutectic}\right)$$

Here $T_\mathrm{pure}$ is the pure-water freezing point (273.15 K), $X_{\mathrm{NH_3}}$ and $X_\mathrm{solute}$ are the dimensionless ammonia and salt fractions in the pore fluid, $\lambda_{\mathrm{NH_3}}$ and $\lambda_\mathrm{solute}$ are their freezing-point depression slopes in K, and $T_\mathrm{eutectic}$ is the 176.0 K eutectic floor.
Even a 5 % ammonia addition lowers freezing from 273 K to 258 K.
Below the freezing point, pore ice acts as a stiff solid; above it, the liquid brine flows with thermally activated viscosity and becomes slightly less dense with warming and ammonia content.

!!! details "Brine freezing slopes, density, and Arrhenius viscosity (`src/physics/volatile_mixtures.jl`)"
    `compute_mixture_freezing_point` enforces floor $\max(T_\mathrm{eutectic}, T_\mathrm{floor})$ with $T_\mathrm{eutectic} = T_\mathrm{floor} = 176.0\;\text{K}$, $\lambda_{\mathrm{NH_3}} = (273.15 - 176.0)/0.33 \approx 294.39\;\text{K}$, and $\lambda_\mathrm{solute} = 50.0\;\text{K}$ ($T_\mathrm{freeze} = 258.43\;\text{K}$ at $X_{\mathrm{NH_3}} = 0.05$, $X_\mathrm{solute} = 0$).
    Fluid density (`compute_mixture_fluid_density`) evaluates $\rho_\mathrm{fluid} = \rho_0[1 - \alpha_\mathrm{th}(T - T_\mathrm{ref}) + \beta_P(P - P_\mathrm{ref})](1 - c_{\mathrm{NH_3}} X_{\mathrm{NH_3}})$ with $\rho_0 = 1000\;\text{kg/m}^3$, $T_\mathrm{ref} = 293.15\;\text{K}$, $P_\mathrm{ref} = 10^5\;\text{Pa}$, $\alpha_\mathrm{th} = 2\times 10^{-4}\;\text{K}^{-1}$, $\beta_P = 4\times 10^{-10}\;\text{Pa}^{-1}$, and $c_{\mathrm{NH_3}} = 0.25$.
    Viscosity (`compute_mixture_fluid_viscosity`) returns $\eta_\mathrm{ice} = 10^{12}\;\text{Pa}\cdot\text{s}$ below $T_\mathrm{freeze}$ and $\eta_0\exp[(E_\mathrm{act}/R_\mathrm{gas})(T^{-1} - T_\mathrm{ref}^{-1})]$ above it ($\eta_0 = 10^{-3}\;\text{Pa}\cdot\text{s}$, $E_\mathrm{act} = 15\;\text{kJ/mol}$, yielding $2.89\times 10^{-3}\;\text{Pa}\cdot\text{s}$ at 250 K and $X_{\mathrm{NH_3}} = 0.20$).

**Where this is checked.** `test/test_volatile_mixtures.jl`.

### Refractory Dust Delivery and Organic Matter Pyrolysis

Inside the inner disk where ices cannot condense, refractory dust grains still deliver large budgets of carbon, sulfur, phosphorus, and trace nitrogen and hydrogen.
Chondritic insoluble organic matter, sulfides, and phosphides lock most of the disk sulfur and phosphorus and more than half of the carbon into solid grains before accretion.

| Element | Chondritic refractory share | Primary solid carrier and reference |
|:---|:---|:---|
| Carbon | 60 % | Insoluble organic macromolecular matter ([Bergin et al., 2026](../reference/bibliography.md#Volatile-Mixtures-and-Refractory-Elements)) |
| Sulfur | 89 % | Iron sulfide grains ([Kama et al., 2019](../reference/bibliography.md#Volatile-Mixtures-and-Refractory-Elements)) |
| Nitrogen, hydrogen | 10 %, 5 % | Organic nitrogen and structural hydrogen ([Alexander et al., 2012](../reference/bibliography.md#Volatile-Mixtures-and-Refractory-Elements)) |
| Phosphorus | 98 % | Schreibersite and phosphate minerals ([Pasek, 2008](../reference/bibliography.md#Volatile-Mixtures-and-Refractory-Elements)) |

As radiogenic heating warms an accreted body past 600 K, insoluble organic matter breaks down by pyrolysis and absorbs latent heat from the surrounding rock.
In the equilibrium formulation, organic carbon and nitrogen decompose progressively between 600 K and 800 K until conversion reaches its 80 % ceiling: 60 % of the reacted carbon remains behind as solid graphite while 40 % enters the mobile gas phase.
Structural organic hydrogen dehydrates separately between 750 K and 850 K.
For runs where heating rates compete with reaction rates, an optional first-order Arrhenius mode integrates time-dependent organic breakdown directly on markers.

!!! details "Pyrolysis equilibrium and Arrhenius equations, enthalpy sink, and configuration"
    Enabling `refractory.active = true` (default `false`; [Configuration Schema](../reference/config_schema.md#refractory)) initializes marker arrays `X_refr_*_m` from `f_refr_C = 0.60`, `f_refr_S = 0.89`, `f_refr_N = 0.10`, `f_refr_H = 0.05`, and `f_refr_P = 0.98`.
    Equilibrium pyrolysis (`evaluate_refractory_pyrolysis`) decomposes refractory C and N above `T_pyrolysis_C = 600.0 K` via $\xi_\mathrm{pyro}(T) = \min(0.80, (T - 600)/250)$ with graphite retention `f_graphite = 0.60`, and dehydrates structural H linearly over 100 K above `T_dehydrate_H = 750.0 K`.

    When `refractory.kinetics_active = true` (default `false`, active above `T_pyro_min = 300.0 K`), `step_refractory_pyrolysis_kinetic` integrates $X_{k,\mathrm{rem}} = X_k\exp(-k_k\Delta t)$ with $k_k = A_k\exp(-E_{a,k}/(R_\mathrm{gas}T))$, $A_\mathrm{C} = A_\mathrm{N} = A_\mathrm{H} = 10^{14}\;\text{s}^{-1}$, $E_{a,\mathrm{C}} = E_{a,\mathrm{N}} = 200\;\text{kJ/mol}$, and $E_{a,\mathrm{H}} = 180\;\text{kJ/mol}$ (clamped to zero for $E_{a,k}/(R_\mathrm{gas}T) > 700$).
    Endothermic reaction enthalpy $\Delta H_\mathrm{pyro} = -(\Delta C\,\Delta h_\mathrm{C} + \Delta N\,\Delta h_\mathrm{N} + \Delta H\,\Delta h_\mathrm{H}) \le 0$ (`dh_pyro_* = 5.0e5 J/kg`) maps onto nodal `DHP`.

**Where this is checked.** `test/test_volatile_mixtures.jl`.

---

## Multi-Species Melt Solubility and Gas Equilibria

### Water, Hydrogen, and Carbon Solubility in Silicate Melt

Once temperatures cross the silicate solidus, volatiles partition between silicate melt and exsolved gas according to fluid pressure and oxygen fugacity ([Redox, Partitioning & Mineralogy](redox_partitioning_mineralogy.md)).
Water dissolves primarily as hydroxyl groups in depolymerized silicate melts, so dissolved water capacity grows with the square root of fluid pressure across peridotitic, basaltic, and lunar magma calibrations ([Burnham, 1979](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Dixon et al., 1995](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Newcombe et al., 2017](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Sossi et al., 2023](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)):

$$w_\mathrm{melt}^{\mathrm{H_2O}} = A_s \sqrt{P_\mathrm{MPa}}$$

Here $w_\mathrm{melt}^{\mathrm{H_2O}}$ is the dissolved melt water concentration in wt %, $P_\mathrm{MPa}$ is the non-negative pore-fluid pressure in MPa, and $A_s$ is the empirical solubility constant (0.40 wt % $\text{MPa}^{-1/2}$ in the default calibration).
Under reducing conditions, molecular hydrogen dissolves separately with a much lower pressure capacity ([Gaillard et al., 2003](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Hirschmann et al., 2012](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).

Carbon is orders of magnitude less soluble in silicate melt than water and splits among three dissolved species according to redox state:
- **Carbon monoxide** dominates in moderately reduced melts ([Armstrong et al., 2015](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Yoshioka et al., 2019](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).
- **Methane** contributes under strongly reducing conditions at high pressure ([Ardia et al., 2013](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).
- **Carbonate ions** dominate in oxidized melts equilibrated with carbon dioxide ([Dixon et al., 1995](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).

The default law for dissolved carbon monoxide ([Armstrong et al., 2015](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)) is a fit to basaltic glasses made at 1 to 3 GPa, those of its authors at 1.2 GPa and those of [Stanley et al. (2014)](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention).
Both laws for carbon monoxide give the mass of dissolved carbon, and Erebus converts it to the mass of dissolved carbon monoxide.

**Known limit.** The 2 laws for dissolved carbon monoxide disagree at low pressure.
In a gas of pure carbon monoxide at 500 to 5000 bar, the law of [Yoshioka et al. (2019)](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention) gives 3.0 to 4.4 times less carbon than the default law, if the fugacity equals the pressure as in Erebus.
Their Table 2 lists the carbon monoxide fugacity and the reduced carbon of each glass, and shows the same.
The basaltic glasses M02, M12 and M13, made at 2080 to 3080 bar, hold 2.3 to 3.8 times less reduced carbon than the default law gives at their fugacity.
At 20000 bar the difference has the other sign: the glasses A897 and A951 hold 1.2 and 2.5 times more than the default law gives.
For M09 (4920 bar) and C398 (10000 bar), the measured concentration of reduced carbon lies within 1 standard deviation of zero.
We exclude both glasses from the ratios because division by a concentration near zero gives unreliable results.
We exclude A914 (30000 bar) because gas could have escaped from its capsule.

Both laws predict more reduced carbon than the measurement for C398.
Table 2 gives −7 ± 60 parts per million (ppm) by mass.
At the reported carbon monoxide fugacity, the default law gives 457 ppm.
The law of [Yoshioka et al. (2019)](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention) gives 251 ppm.
The reported standard deviation of 60 ppm covers the measurement alone.
It excludes uncertainty in the fugacity and scatter in the empirical fits.

A planetesimal has a much lower pressure than any of these experiments, so both laws are extrapolations there.

At graphite saturation, excess carbon forms solid graphite.
The ratio of carbon dioxide to carbon monoxide at this limit follows the same oxidation reaction as in the gas.

!!! details "Water, hydrogen, carbon, and graphite-ceiling formulas"
    In `src/physics/solubility_speciation.jl` (`volatiles.active = false` by default, fixed `volatiles.fO2_delta_IW = -1.0` when `redox.active = false`), four `volatiles.water_law` options use $P_\mathrm{bar} = 10^{-5}\max(0, P_f)$ and $P_\mathrm{MPa} = 10^{-6}\max(0, P_f)$:
    - `:burnham_dixon` (default): $A_s\sqrt{P_\mathrm{MPa}}$ (`water_solubility_coeff = 0.40`).
    - `:sossi_peridotite`: $524.0\sqrt{P_\mathrm{bar}}\times 10^{-4}\;\text{wt}\%$.
    - `:basalt_dixon`: $965.0\sqrt{P_\mathrm{bar}}\times 10^{-4}\;\text{wt}\%$.
    - `:newcombe_lunar`: $683.0\sqrt{P_\mathrm{bar}}\times 10^{-4}\;\text{wt}\%$.

    Hydrogen solubility (`compute_h2_solubility_melt`) uses `:hirschmann2012` ($\log_{10} X_{\mathrm{H_2}} = 1.1008 + 0.5241\log_{10} p_{\mathrm{H_2,bar}}$) or `:gaillard2003` ($X_{\mathrm{H_2}} = 0.163\,p_{\mathrm{H_2,bar}}^{1.252}\;\text{ppmw}$).
    When `volatiles.carbon_active = true` (default `false`), `compute_carbon_solubility_melt` sums $X_\mathrm{C} = X_\mathrm{CO}(M_\mathrm{C}/M_\mathrm{CO}) + X_{\mathrm{CH_4}}(M_\mathrm{C}/M_{\mathrm{CH_4}}) + X_{\mathrm{CO_2}}(M_\mathrm{C}/M_{\mathrm{CO_2}})$ in ppmw from `co_law = :armstrong2015` ($(M_\mathrm{CO}/M_\mathrm{C})\cdot 10^{-0.738 + 0.876\log_{10} p_{\mathrm{CO,bar}} - 5.44\times 10^{-5} P_\mathrm{tot,bar}}$) or `:yoshioka2019_morb` ($10^4(M_\mathrm{CO}/M_\mathrm{C})\cdot 10^{-5.20 + 0.80\log_{10} p_{\mathrm{CO,bar}}}$), methane `:ardia2013` ($X_{\mathrm{CH_4}} = p_{\mathrm{CH_4,GPa}}\exp(4.93 - 1.93 P_\mathrm{tot,GPa})$), and carbonate `:dixon1995` ($x_{\mathrm{CO_2}} = 3.8\times 10^{-7} p_{\mathrm{CO_2,bar}}\exp[-23.0(p_{\mathrm{CO_2,bar}} - 1)/(83.15 T)]$, $X_{\mathrm{CO_2}} = 10^4\cdot 4400 x_{\mathrm{CO_2}}/(36.6 - 44 x_{\mathrm{CO_2}})$).
    At unit graphite activity, the equilibrium constant $K_g$ sets the carbon monoxide fugacity.
    The [gas reactions](#Gas-reactions-at-equilibrium) give the constant $K_{\rm ox}$ for oxidation of carbon monoxide.
    Write $u_i=f_i/(1\,\mathrm{bar})$ for the fugacity of species $i$ relative to the standard pressure.
    The saturation limits are

    $$u_{\mathrm{CO}}=K_g\sqrt{u_{\mathrm{O_2}}},\qquad u_{\mathrm{CO_2}}=K_g K_{\rm ox} u_{\mathrm{O_2}}.$$

    Total pressure alone cannot establish saturation.
    The partial pressures also depend on composition, temperature and oxygen fugacity.

**Where this is checked.** `test/test_volatile_solubility.jl`, `test/test_volatile_solubility_hcns.jl`, and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Zero-dimensional-solubility,-graphite-saturation,-and-crossover-escape).

### Nitrogen, Sulfur Saturation, and Gas-Phase Speciation

Nitrogen dissolves in silicate magma through two distinct mechanisms: weak physical Henry's-law dissolution of molecular $\mathrm{N_2}$ under oxidized conditions, and strong chemical bonding as reduced nitride ($\mathrm{N^{3-}}$) at low oxygen fugacity ([Libourel et al., 2003](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Dasgupta et al., 2022](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).
Lowering oxygen fugacity to two log units below the Iron-Wüstite buffer raises chemical nitride solubility roughly 25-fold under the default [Dasgupta et al. (2022)](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention) calibration (and about 32-fold under [Libourel et al., 2003](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)), turning reduced magma oceans into deep nitrogen reservoirs while oxidized magmas degas $\mathrm{N_2}$ efficiently.

Sulfur dissolves predominantly as sulfide ($\mathrm{S^{2-}}$) in reduced melts, with capacity rising with temperature and melt iron-oxide content ([Gaillard et al., 2021](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Boulliung and Wood, 2022](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Boulliung and Wood, 2023](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).
Dissolved sulfur cannot grow without bound: once the melt reaches its Sulfur Content at Sulfide Saturation (SCSS), dissolved melt sulfur is capped at that sulfide-saturation ceiling ([O'Neill and Mavrogenes, 2002](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Smythe et al., 2017](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).

Six reactions relate the partial pressures of 10 gas species at a given temperature and oxygen fugacity.

!!! details "Nitrogen and sulfur solubility limits"
    The default `nitrogen_law = :dasgupta2022` of `[volatiles]` and `[magma_degassing]` sums $w_\mathrm{phys}^\mathrm{N} = p_{\mathrm{N_2,GPa}}\exp(4.67 + 7.11 x_{\mathrm{SiO_2}} - 13.06 x_{\mathrm{Al_2O_3}} - 120.67 x_{\mathrm{TiO_2}})$ and $w_\mathrm{chem}^\mathrm{N} = \sqrt{p_{\mathrm{N_2,GPa}}}\exp(5908\sqrt{P_\mathrm{tot,GPa}}/T - 1.6\Delta\mathrm{IW})$.
    Both terms are in ppm of nitrogen by weight in the melt, the pressures in GPa and $T$ in K; $x_{\mathrm{SiO_2}}$, $x_{\mathrm{Al_2O_3}}$ and $x_{\mathrm{TiO_2}}$ are the mole fractions of the oxides in the melt.
    Option `:libourel2003` evaluates $K_h f_{\mathrm{N_2}} + 10^4 C_\mathrm{nitride}\sqrt{f_{\mathrm{N_2}}}\,10^{-0.75\Delta\mathrm{IW}}$ (`volatiles.nitrogen_henry_coeff = 0.0603 ppm/bar` and `nitrogen_nitride_capacity = 6.65e-7 wt%/bar^0.5`), while metamorphic organic-N release (`compute_organic_nitrogen_yield`) follows $[1 + \exp(-(T - 550)/50)]^{-1}$.
    The 2 coefficients are Eq. 23 of [Libourel et al. (2003)](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention) in these units: a fit to basalt melt at 1673 to 1698 K, which the code uses at every temperature.
    Below $\Delta\mathrm{IW} \approx -7$ titanium nitride precipitates from their melt, and the melt holds less nitrogen than the law gives.

    With `volatiles.sulfur_active = true` (default `false`), `:boulliung2023` evaluates $\log_{10} C_{\mathrm{S^{2-}}} = 0.225 - \mathcal{S}_\mathrm{melt}/T$ ($\mathcal{S}_\mathrm{melt} = 8045.75, 8921.09, 7842.5\;\text{K}$ for `:basalt`, `:andesite`, `:trachybasalt`, $S_\mathrm{ppmw} = 10^4 C_{\mathrm{S^{2-}}}\sqrt{p_{\mathrm{S_2,bar}}/f_{\mathrm{O}_2}}$), and `:gaillard2022` evaluates $\ln S_\mathrm{ppmw} = 13.8426 - 26476/T + 0.124 x_\mathrm{FeO} + 0.5\ln(p_{\mathrm{S_2,bar}}/f_{\mathrm{O}_2})$.
    The option `include_sulfate = true` of `compute_sulfur_solubility_melt` adds the sulfur that dissolves as sulfate ($\mathrm{S^{6+}}$) in oxidized melts, $10^4 C_{\mathrm{S^{6+}}}\,p_{\mathrm{S_2,bar}}^{0.5} f_{\mathrm{O}_2}^{1.5}$ in ppm by weight, with $\log_{10} C_{\mathrm{S^{6+}}} = -12.948 + \mathcal{S}'_\mathrm{melt}/T$ and $\mathcal{S}'_\mathrm{melt} = 32333.56, 31586.24, 32446.37\;\text{K}$ for the same melts.
    The capacity is in weight percent of sulfur (S), not of $\mathrm{SO_4}$: at 1573 K, $\log_{10} f_{\mathrm{O}_2} = -1.10$ and $\log_{10} f_{\mathrm{S}_2} = -14.6$ the law gives 454 ppm of sulfur, and the basalt glass of [Boulliung and Wood (2022)](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention) holds 450 ppm.
    The settings `include_sulfate`, `sulfide_melt`, `scss_active` and `scss_law` of `[volatiles]` have no effect on a simulation.
    Magma ocean degassing is the only step of a simulation that uses a sulfur solubility law, and it uses the law for basalt without sulfate and without the SCSS limit.
    With `scss_active = true` (default), `scss_law = :smythe2017`, a short form of that model with only the $\mathrm{FeO}$ content of the melt, caps sulfur at $\ln\mathrm{SCSS} = 7.50 - 4500/T + 0.90\ln\max(0.1, x_\mathrm{FeO}) - 2.5\times 10^{-4} P_\mathrm{tot,bar}/T$ (`:oneill2002` omits the pressure term).

### Gas reactions at equilibrium

The gas model treats the mixture as an ideal gas.
Each activity is its partial pressure divided by the standard pressure of 1 bar.
The equilibrium constants come from the NIST-JANAF Thermochemical Tables ([NIST, 1998](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)).

The fit uses temperature $T$ in kelvin and the dimensionless ratio $x=T/(1000\,\mathrm{K})$.
For each reaction as written, the dimensionless equilibrium constant $K$ satisfies

$$\log_{10} K = a/T + b + c\ln x + d x .$$

!!! details "Reactions and coefficients"
    The first 6 rows describe gas reactions.
    The coefficients $b$, $c$ and $d$ are dimensionless.
    The last row gives $K_g$ for carbon monoxide in equilibrium with graphite.
    The second row gives $K_{\rm ox}$.

    | Reaction | $a$ (K) | $b$ | $c$ | $d$ |
    |:---|---:|---:|---:|---:|
    | Water, $\mathrm{H_2}+\tfrac12\mathrm{O_2}\rightleftharpoons\mathrm{H_2O}$ | 12563.6175 | -2.5000042 | -0.3504190 | 0 |
    | Carbon dioxide, $\mathrm{CO}+\tfrac12\mathrm{O_2}\rightleftharpoons\mathrm{CO_2}$ | 14879.3828 | -4.6558772 | 0.1376443 | 0 |
    | Sulfur dioxide, $\tfrac12\mathrm{S_2}+\mathrm{O_2}\rightleftharpoons\mathrm{SO_2}$ | 18900.4354 | -3.8150712 | 0.0040938 | 0 |
    | Methane, $\mathrm{CO}+3\mathrm{H_2}\rightleftharpoons\mathrm{CH_4}+\mathrm{H_2O}$ | 10127.6265 | -12.4391601 | -2.5803310 | 0.9044351 |
    | Ammonia, $\tfrac12\mathrm{N_2}+\tfrac32\mathrm{H_2}\rightleftharpoons\mathrm{NH_3}$ | 2411.1774 | -5.6311912 | -0.3820360 | 0 |
    | Hydrogen sulfide, $\mathrm{H_2}+\tfrac12\mathrm{S_2}\rightleftharpoons\mathrm{H_2S}$ | 4424.0347 | -2.2753772 | -0.2339011 | 0 |
    | Graphite, $\mathrm{C}+\tfrac12\mathrm{O_2}\rightleftharpoons\mathrm{CO}$ | 5635.6979 | 4.8187768 | -0.2373467 | 0 |

    The fits use the logarithms of the formation constants of water (H-064), methane (C-067), carbon monoxide (C-093) and carbon dioxide (C-095).
    Sulfur dioxide (O-034) and hydrogen sulfide (H-080) each require subtraction of half the logarithmic formation constant of molecular sulfur (S-012).
    Table H-083 gives the formation constant of ammonia.

The fits use tabulated values at intervals of 100 K from 300 to 2400 K.
The methane fit excludes the 4 test temperatures of 700, 1000, 1400 and 2000 K.
The other fits use all 22 temperatures.
The tests compare the reaction quotients with the tables to within 0.05 in $\log_{10} K$.
Outside 300 to 2400 K, the gas and graphite fits use the constant at the nearest endpoint.
This keeps the constants finite for cold gas, but the values can differ greatly from equilibrium at the actual temperature.
For example, at 200 K the value of $\log_{10} K$ for sulfur dioxide is about 31 units below the tabulated reaction value.
The error bound applies only to the tested temperatures.

**Where this is checked.** `test/test_volatile_solubility_hcns.jl` and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Zero-dimensional-solubility,-graphite-saturation,-and-crossover-escape).

---

## Solid Mineral Retention During Decompression

Pressure-driven melt solubility drops to zero under space vacuum, yet real achondrites and mantle xenoliths retain tens of parts per million of structurally bound volatiles inside crystalline olivine and pyroxene lattice defects ([Hirschmann et al., 2006](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Shcheka et al., 2006](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Li et al., 2013](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Peslier et al., 2017](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Hirschmann, 2018](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).
Without a solid retention floor, simulated vacuum decompression would artificially strip solid crusts completely dry.

When nominally anhydrous mineral (NAM) retention is enabled, each rock parcel protects a small mineral-hosted floor (50 ppmw water, 50 ppmw carbon, 5 ppmw nitrogen, and 100 ppmw sulfur by default) below the solidus.
As temperatures rise above the solidus or melt fraction grows, crystal lattices break down and the protected retention floor decays smoothly toward zero, allowing only the mobile volatile excess above the floor to exsolve into gas or pore water.

!!! details "Retention floor modes, mass-balance split, and porosity coupling"
    Setting `retention.active = true` (default `false`; [Configuration Schema](../reference/config_schema.md#retention)) evaluates floor $C_\mathrm{ret}$ from `C_floor` (`50, 50, 5, 100 ppmw`), `T_solidus_ref = 1400.0 K`, and `dT_retention = 200.0 K` under three modes:
    - `:nams_exponential` (default): $C_\mathrm{ret}(T) = C_\mathrm{floor}$ for $T \le T_\mathrm{solidus,ref}$ and $C_\mathrm{floor}\exp[-(T - T_\mathrm{solidus,ref})/\Delta T_\mathrm{ret}]$ above it.
    - `:linear_melt_blend`: $C_\mathrm{ret}(F_m) = C_\mathrm{floor}\max(0, 1 - F_m)$.
    - `:constant_floor`: $C_\mathrm{ret} = C_\mathrm{floor}$.

    For bulk concentration $C_\mathrm{bulk} \ge C_\mathrm{ret}$ with equilibrium melt solubility $S_\mathrm{eq}$, mobile excess $C_\mathrm{mob} = C_\mathrm{bulk} - C_\mathrm{ret}$ splits into retained-plus-dissolved $C_\mathrm{sol} = C_\mathrm{ret} + \min(C_\mathrm{mob}, S_\mathrm{eq})$ and exsolved $C_\mathrm{exs} = \max(0, C_\mathrm{mob} - S_\mathrm{eq})$, whereas $C_\mathrm{bulk} < C_\mathrm{ret}$ sets $C_\mathrm{exs} = 0$.
    When `magma_degassing.active = false`, only exsolved $\mathrm{H_2O}$ feeds aqueous porosity $\phi_m$ (weighted by silicate fraction $1 - X_{\mathrm{fe,bulk},m}$).
    The gas adds the volume $v_g$ per volume of the solid of the marker, and the solid keeps its volume.
    The new porosity follows from $\phi_m'/(1 - \phi_m') = \phi_m/(1 - \phi_m) + v_g$.
    The pores take gas only up to the largest porosity $\phi_{\max}$ (`poroelasticity.phimax`), and the rest stays in the melt.

**Where this is checked.** `test/test_volatile_retention.jl`.

---

## Cold Surface Venting and Cryogenic Sealing

### Boundary Pressure Drainage, Ice Sealing, and Cold-Trap Back-Pressure

Outward pore-water migration in heated chondrite parent bodies drives overpressured fluids toward the low-pressure planetary surface ([Young et al., 1999](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
Two surface boundary regimes control how that fluid escapes:
- **Continuous Darcy drainage** lets pore fluid seep steadily across rock-air faces whenever interior fluid pressure exceeds the surface back-pressure.
- **Episodic hydrofracture venting** keeps the outer lid sealed until fluid overpressure exceeds the tensile strength of the rock, triggering sudden fracture release ([Manga and Wang, 2007](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Fu and Elkins-Tanton, 2014](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Neveu et al., 2015](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

When cryogenic ice sealing is active, subfreezing surface temperatures freeze rising water into pore throats and reduce boundary permeability exponentially below `venting.t_freeze` (273.15 K by default, or $\min(T_\mathrm{freeze}, T_\mathrm{liq})$ when `thermodynamics.brine_freezing_active = true`; see [Saline-Brine Freezing-Point Depression](hydration_and_hydrothermal.md#Saline-Brine-Freezing-Point-Depression-and-Alkaline-Pore-Fluids)) unless a hydrofracture breaks the lid open.
This option acts on rock that still holds liquid water, because rock without liquid water has no open vent at all ([Ice Stays in the Rock](#Ice-Stays-in-the-Rock)).
At the surface, the pressure of the water cannot fall below either the ambient nebular pressure or the local ice-sublimation vapor pressure.
The centre of a surface cell lies below the surface, so the water there also carries the weight of the water above it.
The closing pressure $P_\mathrm{vent}$ of a cell in Pa is the sum of the pressure at the surface and this weight per area.
It opposes outward drainage, and water at rest under its own weight stays in the pores.
The venting rate $S_\mathrm{vent}$ of a grid cell, in $\text{s}^{-1}$, is the volume of water that leaves per cell volume and time.
It is the sum over the faces between this cell and the air.
A cell belongs to the body if at least half of its markers are rock.
The code finds these cells from the markers in each step, so the vents follow a surface that sinks when the pores close.
The vents take no water in, and they take at most the water $S_\mathrm{max}$ that the cell can give in the step:

$$S_\mathrm{vent} = \min\!\left(\max\!\left(0,\,\sum_\mathrm{faces} C_\mathrm{face}(P_f - P_\mathrm{vent})\right),\,S_\mathrm{max}\right), \qquad S_\mathrm{max} = \max\left(0,\, A - \nabla\cdot\mathbf{q}_D\right)$$

Here $P_f$ is the pore-fluid pressure of the cell in Pa, and $C_\mathrm{face}$ is the hydraulic conductance of a face in $\text{Pa}^{-1}\text{s}^{-1}$.
The Darcy flux in the rock is $\mathbf{q}_D$ in m/s, so $\nabla\cdot\mathbf{q}_D$ is the water that the cell loses to its neighbours, per cell volume and time.
The free water $A$ in $\text{s}^{-1}$ is the liquid volume $V_\mathrm{drain}$ that a vent can take from the rock markers around the node after the reaction of the step, divided by the cell volume and by the time step $\Delta t$ ([Ice Stays in the Rock](#Ice-Stays-in-the-Rock)).
It counts only the pores above the smallest porosity $\phi_{\min}$, which is `poroelasticity.phimin`.
Water that flows into a surface cell can therefore leave in the same step, also where the pores of the cell are full.

This rule gives 3 states of a surface cell:

| State | When | Outflow | Pressure of the water |
|:---|:---|:---|:---|
| closed | $P_f \le P_\mathrm{vent}$, or the cell has no liquid water to give | 0 | the water stays, and its pressure follows from the rock and the flow |
| open | the conductance passes less than $S_\mathrm{max}$ | $\sum C_\mathrm{face}(P_f - P_\mathrm{vent})$ | close to $P_\mathrm{vent}$ if the conductance is large |
| limited | the conductance could pass more than $S_\mathrm{max}$ | $S_\mathrm{max}$ | above $P_\mathrm{vent}$, so that the pores shrink by the water that leaves them |

A limited cell gives up its free water and passes on all water that flows in.
The solver fixes the state of each cell, solves the pressures and compares the outflow with the rule above.
If a cell belongs to another state, it takes this state and the solver repeats the solution.
The pressure equation, the markers and the counter of the vented water therefore use the same rate.

Vent permeability depends on pressure in `hydrofracture_gated` mode and in `darcy_sink` mode with `poroelasticity.hydrofracture = true`.
An ordinary pass computes the flow at fixed rock viscosity and resistance to fluid flow.
Each pass sets vent permeability from the pressures at its start.
If the solver repeats the pressure solve to settle the vent states, it uses the same initial pressures.
An open vent discharges at a rate set by the solved pore pressure.
A limited vent discharges only the available water.

With `poroelasticity.hydrofracture = true`, the direct solver can try a joint solution if the ordinary passes fail.
An ordinary pass tests the candidate against the [limits for the joint solution](nonlinear_iterations.md#Joint-Solution-of-Flow,-Yield-Viscosity,-and-Fracture-Resistance).
To accept the candidate directly, the solver recalculates vent permeability from the pressures that this pass returns.
The new outflow must agree with the outflow of the pass within tolerance.
If the pass shortens the time step and misses a limit, ordinary passes can resume without this extra outflow check.

!!! details "Ice-sealing permeability, Clausius-Clapeyron cold trap, and conductance formulas"
    With `venting.active = true`, the mode `hydrofracture_gated` requires $P_t - P_f \le -\sigma_t$ for a vent to open.
    Here $P_t$ is the total pressure and $\sigma_t$ is the positive tensile strength of the rock, both in Pa.
    The mode `darcy_sink` also allows drainage without a fracture.
    The setting `venting.ice_sealing = true` reduces boundary permeability $k_v$ (`1e-11 m^2`) below $T_\mathrm{freeze} = 273.15\;\text{K}$ (`dt_seal = 10.0 K`, floor ratio $r_{\min} = 10^{-6}$) to $k_\mathrm{eff}(T) = k_v[(1 - r_{\min})\exp(-(T_\mathrm{freeze} - T)/\Delta T_\mathrm{seal}) + r_{\min}]$.
    Face conductance is $C_\mathrm{face} = (k_\mathrm{face}/(\eta_f \Delta^2))\,c_\mathrm{factor}\,f_\mathrm{cell}\,m_F$ (`venting.conductance_factor = 1.0`, melted fraction $f_\mathrm{cell}$ of the pore water of the cell, spherical area weight $m_F$).
    Here $\eta_f$ is the viscosity of liquid water at all temperatures, `materials.etafluidmm[2]`, in $\text{Pa}\cdot\text{s}$.
    Here $\Delta$ is the grid spacing in m.
    `compute_vent_conductance!` sets the conductance and the closing pressure $P_\mathrm{vent}$.
    In an ordinary pass, the function uses the initial pressures of the pass to calculate the conductance.
    `_add_vent_rows!` adds the outflow to the water equation of the cell.
    The row of a limited cell leaves out $\nabla\cdot\mathbf{q}_D$, because the inflow and the vents cancel.
    The reaction frees water in this row as a mean over the markers around the node, and this mean can exceed the free pores of a cell with little rock.
    The code then uses the freed water for $A$ (`_free_water`), so that no water without a place raises the pressure of the cell.

    `rock_cells` gives the share of rock in each cell and the cells of the body; a cell with air that the body encloses counts as rock.
    The closing pressure is $P_\mathrm{vent} = P_\mathrm{surf} + \rho_f\,g\,(R_s^2 - r^2)/(2r)$.
    Here $\rho_f$ is the density of the water, `materials.rhofluidm[2]`, in $\text{kg/m}^3$, and $g$ is the inward gravity at the centre of the cell in $\text{m/s}^2$.
    The centre of the cell lies at the distance $r$ in m from the centre of the body.
    The radius of the surface, $R_s$ in m, is the one of a circle with the area of the rock.
    The second term is the weight of a water column from $r$ to $R_s$ (`_water_weight_above`), with a gravity that grows with $r$ as in a uniform body.

    Cold-trap pressure (`compute_venting_pressure`) evaluates $P_\mathrm{surf} = \max(P_\mathrm{amb}, \min(P_\mathrm{sat}(T_\mathrm{surf}), P_\mathrm{triple}))$, returning $P_\mathrm{amb}$ for supercritical hyper-volatiles ($\mathrm{H_2, N_2, CO, CH_4}$).
    For `:H2O`, $P_\mathrm{sat}$ follows Clausius-Clapeyron ice sublimation below the triple point ($T_0 = 273.16\;\text{K}$, $P_0 = 611.66\;\text{Pa}$, $L_\mathrm{sub} = 2.83\times 10^6\;\text{J/kg}$, $R_v = 461.5\;\text{J/(kg}\cdot\text{K)}$) and [Buck (1981)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) above it.

**Where this is checked.** [Vents of a Drained Sphere](../validation/drained_sphere.md), `test/test_venting_thermodynamics.jl`, `test/test_venting_darcy_sink.jl`, `test/test_hydrofracture_venting.jl`, and, for `venting.mode = :darcy_sink` drainage, [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Formation-time-retention-and-dehydration-sweeps,-and-body-radius-escape).

### Ice Stays in the Rock

Ice does not flow through a crack, so a surface vent takes liquid water only.
A frozen shell therefore keeps its water, and rock that holds both ice and water gives up the water alone.

Each rock marker has a temperature, and this temperature sets the melted fraction of its pore water, a number from 0 to 1 ([Conservative Pore-Ice Fusion](hydration_and_hydrothermal.md#Conservative-Pore-Ice-Fusion-at-273-K)).
Let $f$ be its value at the start of the step.
A vent can take this volume from a marker:

$$V_\mathrm{drain} = \max\left(0,\; \min\left(V_p - V_{p,\min},\; f\,V_p\right)\right)$$

Here $V_p$ is the pore volume of the marker in $\text{m}^3$ (in $\text{m}^2$, per metre of depth, with planar flow), and $V_{p,\min}$ is its pore volume at the smallest porosity $\phi_{\min}$.
A vent cannot take more than the marker holds as liquid, and it cannot empty the pores below $\phi_{\min}$.
The conductance of a rock-air face follows the same idea.
It is proportional to the melted fraction $f_\mathrm{cell}$ of all pore water of the rock around the node, so a frozen cell has no open vent.
This also holds for a cell that a hydrofracture has opened.

**The heat of the ice that stays.**
Ice and water of one marker have the same temperature, and this temperature fixes their ratio.
When a vent takes liquid water, the rest holds too much ice for its temperature.
A part of this ice melts, takes its heat of fusion from the rock, and the rock cools:

$$\Delta H = \rho_\mathrm{ice} L_f \left[(1 - f_1)\,\Delta V_\mathrm{own} + (1 - g)\,\Delta V_\mathrm{flow}\right]$$

Here $\Delta H$ is the heat in J that the rock gives (in J/m with planar flow), and $L_f = 333.55\;\text{kJ/kg}$ is the heat of fusion.
The melted fraction $f_1$ belongs to the temperature of the marker after the thermal solve of the step.
The density of the pore ice $\rho_\mathrm{ice}$ is `thermodynamics.rho_ice`, $1000\;\text{kg/m}^3$ by default.

The vented water has 2 parts, in the unit of $V_p$.
The Darcy flow brings the part $\Delta V_\mathrm{flow}$ to the marker in the same step, and $\Delta V_\mathrm{own}$ is the rest.
The flow moves the pore water of a cell as it is, liquid and ice, so $g$ is the melted fraction of the water that flows in, a mean over the cells that it comes from.
The vents take the water that flows in first, and then the water that the pores held before.
Water that flows on into the next cell needs no heat, because it takes its ice with it.
Liquid water ($g = 1$) that replaces all vented water of a marker therefore does not cool this marker, although it holds ice.

If a vent takes water for a long time, the rock cools to the start of the melting range, and the rest of its pore water stays as ice.
Rock that starts near the end of the melting range can melt its last ice before this.
With `thermodynamics.ice_latent_heat = false` the ice melts at one temperature, so $f$ is 0 or 1 and no heat is needed.

**What the vents leave out.**
Ice can also leave a cold body as vapour, and the code does not follow this loss.
A dry layer grows at the surface, and the vapour must pass through it.
[Schorghofer and Hsieh (2018)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) give its depth $z$ in m after the time $t$ in s (Eq. 47), as long as the layer is thin against the radius of the body:

$$z = \sqrt{2 D t\,\rho_\mathrm{vap}/\rho_\mathrm{ice}}$$

Here $\rho_\mathrm{vap}$ is the density of the vapour over ice in $\text{kg/m}^3$, and $\rho_\mathrm{ice} = 927\;\text{kg/m}^3$ is the density of ice at these temperatures.
The diffusivity $D$ of the vapour in the pores in $\text{m}^2/\text{s}$ is $D = \bar{v}\,\zeta/3$, with the pore size $\zeta$ in m and the mean thermal speed $\bar{v}$ of the molecules in m/s.
The porosity does not appear, because it reduces the flow of the vapour and the amount of ice by the same factor.
The table uses the vapour pressure of [Murphy and Koop (2005)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation), Eq. 7, a vacuum outside and a time of 1 Myr.
The last column is the share of the ice of a body with a radius of 50 km.

| Temperature [K] | Pore size | Dry layer [m] | Share of the ice [%] |
|:---:|:---:|:---:|:---:|
| `170` | 1 cm | `31` | `0.18` |
| `170` | 0.1 mm | `3.1` | `0.018` |
| `200` | 1 cm | `440` | `2.6` |
| `200` | 0.1 mm | `44` | `0.26` |

These values are upper limits, because gas of the disk slows the vapour down and the evaporation cools the ice.
At 170 K the dry layer is much thinner than a grid cell of some 100 m, but at 200 K with large pores a body loses some percent of its ice.

**What other models do.**
Published models limit the loss of water or gas in different ways.
None of the 4 papers below describes a limit by the water that a cell can give in a time step, and none of them lets ice flow through the rock.

| Model | What limits the outflow | Where |
|:---|:---|:---|
| [Young (2001)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) | the melting rate of the ice in the rock; the pores are open to the vacuum, and water that arrives in the cold shell freezes | p. 2097 |
| [Fu et al. (2017)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) | Darcy flow that compaction drives; a frozen or wet outer zone vents where the fluid pressure exceeds the weight of the rock and its tensile strength | Eq. 6.1, p. 117; p. 129 |
| [Peng and Valencia (2026)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) | the production of the gas; a valve holds the gas at a fixed pressure, and all gas above it leaves | Eqs. 27, 31 to 33, pp. 5 and 6 |
| [Lichtenberg et al. (2019)](../reference/bibliography.md#Primary-References) | no flow law; rock that reaches 1223 K has lost its water | Eq. 3, Methods |

**Known limits.**

- The melted fraction does not tell whether the liquid pores connect to the surface.
- Flow inside partly melted rock moves ice and water in the same share as their volumes.
  Outside of the vented water it carries no heat of fusion, so warm water that flows into frozen rock freezes there without heating it.
- The code takes the heat $\Delta H$ after the thermal solve of the step, so the largest temperature change per step does not include it.
- A marker does not cool below the lowest of 3 temperatures: its own before the vents take water, the temperature of the disk around the body, and the start of the melting range.
  A marker that freezes in the step in which its vent empties it can reach this limit, and the rest of $\Delta H$ is then lost from the heat balance.
- With `retention.venting_drainage_active`, a vent also takes the dissolved volatiles out of the minerals of a frozen marker beside a melted one.

!!! details "Melted fraction of the markers, rate limit and heat of fusion in the code"
    `pore_liquid_fractions!` evaluates $f$ for each marker from its temperature at the start of the step, and `_melt_vented_ice!` evaluates $f_1$.
    `drainable_pore_volume` gives $V_\mathrm{drain}$, and `pore_water_share!` gives $f_\mathrm{cell}$, the mean of $f$ over the rock markers around a pressure node, weighted with their pore volumes.
    In a cell with ice, the markers supply the vent in proportion to $V_\mathrm{drain}$ until this volume runs out.
    They share any excess loss in proportion to their pore volume.
    A frozen marker loses no pore water to a vent while the other markers can supply it from their drainable liquid.
    `_inflow_ice_share` gives $1 - g$ for each pressure node, the mean share of ice in the cells upstream after the thermal solve, weighted with their fluxes into the cell.
    A marker gets the inflow and its ice from the 4 nodes around it.
    `_melt_vented_ice!` takes the heat $\Delta H$ after the marker update, with the heat capacity of the rock and the water that stay.
    This heat capacity counts the metal of the rock if `coreformation.percolation_active`, `coreformation.settling_active` or `metal_partition.active` is on.
    A step without a pressure solve (`solver.stokes_skip_active`) keeps the last vent rate only while $f_\mathrm{cell}$ of the surface cells stays close to its value in the last solve.
    The rule is the same for every `venting.species`, because the pores hold water in the budget.

**Where this is checked.** [Drying rock and frozen vents](../validation/ice_hydration.md#Drying-rock-in-closed-pores,-and-ice-that-the-vents-leave) and `test/test_rock_and_ice_volume.jl`.

### Porosity Drainage, Evaporative Cooling, and Vented Gas Speciation

Each surface venting step drains liquid pore water from near-surface rock markers, cools the venting shell by the heat of evaporation of this water, and sweeps out mobile dissolved volatiles and pyrolysis gases together without double-counting water mass.
Total vented water sums the drained pore-fluid mass and any mobile mineral-hosted water extracted during the same step.

When surface gas speciation is active, the combined elemental flux of hydrogen, carbon, nitrogen, sulfur, and oxygen re-equilibrates chemically at the surface pressure, temperature, and redox state before entering the atmosphere or escaping to space.
Any carbon exceeding the surface graphite saturation ceiling accumulates in the atmospheric condensed-graphite inventory, while net oxygen exchanged with the rock buffer is recorded in the atmospheric oxygen-buffer accumulator.

!!! details "Marker drainage equations, 3-D spherical mass weights, and redox coupling"
    Rock markers (`tm < 3`) lose the vented water together with the water of the Darcy flow in one step per amount of rock ([Governing Equations](governing_equations.md#Pore-Water-of-the-Rock-Markers-and-the-Water-Budget)).
    `settle_vents!` repeats the solution until each vent has the state that belongs to the solved pressures and fluxes.
    The outflow of the solved row and the outflow of the rule then differ by less than $10^{-9}$ of a cell volume in the step.
    If a set of states comes back, each vent that jumps between 2 states is opened.
    If this set was also solved before, or after 20 repeated solutions, the step does not converge, and the run repeats it with a shorter time step.
    In a cell without ice, the vents first take water that enters the cell in the same step.
    In a cell with ice, a marker can use only its own share of the inflow to supply its vent loss.
    The code assigns the rest of the vent loss to water stored in the pores.
    If this loss would reduce porosity below its minimum, the code adds water to restore the minimum and records that addition separately.
    The [water budget](governing_equations.md#Pore-Water-of-the-Rock-Markers-and-the-Water-Budget) describes how the markers share the loss when the available liquid runs out.
    In the next equation $\rho_f$ is the density of the pore water in $\text{kg/m}^3$.
    `M_vent_total` counts the vented pore water in kg, over the ring length $2 r_m$ of a marker at the distance $r_m$ from the centre; `venting.latent_cooling = true` (default) applies volumetric cooling $Q_\mathrm{lat} = -L_\mathrm{vap}\rho_f S_\mathrm{vent} \le 0$ in $\text{W/m}^3$.
    The vented water is liquid, so it needs the heat of evaporation $L_\mathrm{vap} = L_\mathrm{sub} - L_f = 2.496\times 10^6\;\text{J/kg}$.
    Here $L_\mathrm{sub}$ is the heat of sublimation (`venting.L_sublimation`) and $L_f = 3.3355\times 10^5\;\text{J/kg}$ is the heat of fusion of ice (`thermodynamics.Lᶠ`).

    With `retention.venting_drainage_active = true` (`chi_vent = 1.0`), mobile volatiles and marker carbon gases (`nCO_m`, `nCO2_m`, `nCH4_m`) decay via $C_\mathrm{mob}(t+\Delta t) = C_\mathrm{mob}(t)\exp(-S_\mathrm{vent}\chi_\mathrm{vent}\Delta t)$, giving $m_{\mathrm{H_2O}} = m_\mathrm{pore} + m_\mathrm{mineral}$.
    When `volatiles.speciation_active = true` (default `false`), `speciate_vented_volatiles` equilibrates vented $(M_\mathrm{H}, M_\mathrm{C}, M_\mathrm{N}, M_\mathrm{S}, M_\mathrm{O})$ at $(P_\mathrm{surf}, T_\mathrm{surf}, \Delta\mathrm{IW})$, returning condensed `m_graphite` (added to `AtmosphereState.m_graphite`) and rock-to-gas oxygen removal `dO_buffer` (subtracted into `AtmosphereState.dO_buffer` in `src/simulation/steps/evolve_atmosphere.jl` without modifying marker ferric-to-ferrous arrays; standalone `apply_buffer_oxygen!` is available for direct redox-buffer coupling).

**Where this is checked.** `test/test_venting_integration.jl` and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Formation-time-retention-and-dehydration-sweeps,-and-body-radius-escape).
