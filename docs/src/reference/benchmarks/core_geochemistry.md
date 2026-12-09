# Metal-Silicate Volatile Partitioning and Core Geochemistry

This page documents the physical formulation, calibrated thermodynamic parameterizations, and numerical validation of metal-silicate volatile partitioning during iron core formation in `Erebus.jl`.
The model couples calibrated multicomponent partition coefficients $D_i^{\text{met/sil}}$ for H, C, N, and S with dynamic alloy solubility ceilings, coupled melt-frame phase equilibration, sulfur density feedback, and conservative advective transport.

---

## 1. Physical Motivation

Volatile elements (hydrogen, carbon, nitrogen, and sulfur) control the atmospheric budget, internal oxidation state, and volatile distribution of differentiated rocky bodies.
During early planetesimal differentiation, metallic iron-nickel-sulfur liquids separate from coexisting silicate melts.
Siderophile and chalcophile volatiles dissolve into the descending metallic liquid and enter the planetesimal core.

Magmatic iron meteorites (groups IIAB, IIIAB, IVA, and IVB) sample the metallic cores of differentiated planetesimals formed within the first few million years of Solar System history.
Geochemical measurements of these meteorite groups show distinct volatile signatures ([Grewal et al., 2021a](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Shi et al., 2022](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)):

1. **Group IIAB**: Formed in sulfur-rich parent bodies ($w_{\text{S}} \approx 10\text{ to }17\text{ wt}\%$), showing suppressed carbon contents ($100\text{ to }350\text{ ppmw}$) and elevated nitrogen ($15\text{ to }35\text{ ppmw}$) with sub-chondritic $(\text{C}/\text{N})_{\text{metal}}$.
2. **Group IIIAB**: Formed at moderate sulfur contents ($w_{\text{S}} \approx 5\text{ to }10\text{ wt}\%$), retaining higher carbon ($250\text{ to }550\text{ ppmw}$) alongside $10\text{ to }26\text{ ppmw}$ nitrogen.
3. **Group IVA**: Depleted in sulfur ($w_{\text{S}} \approx 1\text{ to }2.5\text{ wt}\%$) and moderately depleted in carbon ($30\text{ to }150\text{ ppmw}$) and nitrogen ($2\text{ to }8.5\text{ ppmw}$).
4. **Group IVB**: Refractory and volatile-poor ($w_{\text{S}} < 0.5\text{ wt}\%$, $\text{C} < 60\text{ ppmw}$, $\text{N} < 3\text{ ppmw}$); these low abundances point to high-temperature precursor depletion or open-system degassing.

Reproducing these observations requires calibrated partition laws that capture dissolved alloy sulfur and carbon interactions, silicate melt polymerization ($\text{NBO/T}$), dissolved melt water, and opposing redox slopes between carbon and reduced nitride species.

---

## 2. Theoretical Formulation

The full equations for metal-silicate volatile partitioning, normative accessory mineral crystallization, and conservative drift-flux transport appear in [Iron Core Formation and Metal Segregation](../../explanations/core_formation.md).

Key constitutive relations validated on this page (where Julia functions accept pressure in Pa and temperature $T$ in K, while regression equations write $P$ in GPa) include:

**Nernst Partition Coefficient ($D_i^{\text{met/sil}}$).**

$$D_i^{\text{met/sil}} = \frac{C_i^{\text{metal}}}{C_i^{\text{silicate}}}$$

**Carbon Partitioning (`model_carbon`, default `:li2016`; [Li et al., 2016](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2019a](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).**

$$\log_{10} D_{\text{C,ox}} = \frac{2920}{T} + \frac{115 P}{T} - 0.66 \, \text{NBO/T} - 0.15 \, \Delta\text{IW} - 0.17 \, X_{\text{H}_2\text{O}} - 2.9 \, x_{\text{Ni}} + 2.26$$

$$\log_{10} D_{\text{C,red}} = 0.19 \, \Delta\text{IW} - \Phi(X_{\text{H}_2\text{O}}) - 2.6 \, x_{\text{Si}} + 4.0, \quad \Delta_{\text{S}} = -\frac{0.0050}{\ln 10} (100 \, w_{\text{S}})^2$$

$$\log_{10} D_{\text{C}} = -\frac{1}{4} \log_{10}\!\left(10^{-4 \log_{10} D_{\text{C,ox}}} + 10^{-4 \log_{10} D_{\text{C,red}}}\right) + \Delta_{\text{S}}$$

Here $P$ is pressure [GPa], $X_{\text{H}_2\text{O}}$ is molar water fraction in silicate melt, and $\Phi(X_{\text{H}_2\text{O}}) = 26.9 \, X_{\text{H}_2\text{O}}$ for $X_{\text{H}_2\text{O}} \le 0.050$ with a $C^1$-continuous logarithmic mass-action continuation above $0.050$.
Alternative models `:chi2014` ([Chi et al., 2014](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Campbell et al., 2009](../bibliography.md#Thermodynamics-Redox-Buffers-and-Gas-Speciation)) and `:blanchard2022` ([Blanchard et al., 2022](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), plus optional `non_henrian_carbon` activity scaling ([Grewal et al., 2021b](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), are selectable in `[metal_partition]`.

**Nitrogen Partitioning (`model_nitrogen`, default `:shi2022`; [Shi et al., 2022](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).**

$$\log_{10} D_{\text{N}} = -0.38 + \frac{3370}{T} + \frac{75 P}{T} + 0.56 \, \text{NBO/T} + 0.47 \, \Delta\text{IW} + 1.97 \log_{10}(1 - x_{\text{S}}) + 5.73 \log_{10}(1 - x_{\text{C}}) + 3.88 \log_{10}(1 - x_{\text{Ni}}) + 5.52 \log_{10}(1 - x_{\text{Si}})$$

Selectable alternatives `:grewal2021` ([Grewal et al., 2021a](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) and `:grewal2019b` ([Grewal et al., 2019b](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) evaluate $\ln D_{\text{N}}$ regressions in silicate $\text{FeO}$ content [wt%] derived from [Holzheid et al. (1997)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry).

**Hydrogen Partitioning (`model_hydrogen`, default `:tagawa2021`; [Tagawa et al., 2021](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Dasgupta et al., 2024](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).**

$$\log_{10} D_{\text{H}} = 0.692 - \frac{4590}{T} + \frac{141 P}{T} - 0.25 \, \Delta\text{IW} + \log_{10}\!\left(\frac{M_{\text{sil}}}{M_{\text{alloy}}}\right)$$

Selectable alternatives `:malavergne2019` ([Malavergne et al., 2019](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) and `:clesi2018` ([Clesi et al., 2018](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) cover low-pressure and intermediate-pressure hydrous silicate melts.

**Sulfur Partitioning (`model_sulfur`, default `:boujibar2014`; [Boujibar et al., 2014](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).**

$$\log_{10} D_{\text{S}} = \frac{405}{T} + \frac{136 P}{T} + \log_{10} X_{\text{FeO,wt}\%} - \log_{10} C_{\text{S}} + 32 l_{\text{Si}} + 181 l_{\text{Si}}^2 + 305 l_{\text{Si}}^3 + 30.2 \log_{10}(1 - w_{\text{C}}) + 1.13 \log_{10}(1 - w_{\text{Fe}}) + 10.7 \log_{10}(1 - w_{\text{Ni}}) - 3.72$$

Here $\log_{10} C_{\text{S}} = -5.498 + 3.15 \, X_{\text{FeO,mol}}$ is peridotite sulfide capacity ([Haughton et al., 1974](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) and $l_{\text{Si}} = \log_{10}(1 - w_{\text{Si}})$, with `:suer2017` ([Suer et al., 2017](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) available up to $91\text{ GPa}$.

**Coupled Melt-Frame Phase Equilibration and Dynamic Saturation Ceilings.**
Metal-silicate partitioning equilibrates liquid metal against molten silicate with $C_{i,\text{sil\_melt}} = C_{i,\text{sil\_bulk}} / F_{\text{melt}}$.
For total volatile mass $M_{i,\text{tot}} = m_{\text{sil}} C_{i,\text{sil\_bulk}} + m_{\text{met}} C_{i,\text{met}}$ with $m_{\text{met}} = X_{\text{fe,bulk}} \rho_{\text{metal}}$, unconstrained equilibrium concentrations satisfy:

$$C_{i,\text{sil\_melt}}^{\text{eq}} = \frac{M_{i,\text{tot}}}{m_{\text{sil}} F_{\text{melt,eff}} + m_{\text{met}} D_i}, \quad C_{i,\text{met}}^{\text{eq}} = D_i \, C_{i,\text{sil\_melt}}^{\text{eq}}, \quad C_{i,\text{sil\_bulk}}^{\text{eq}} = F_{\text{melt}} \, C_{i,\text{sil\_melt}}^{\text{eq}}$$

Here $F_{\text{melt,eff}} = \max(F_{\text{melt}}, 10^{-4})$ prevents division by zero at incipient melting.
With `dynamic_saturation_caps = true` (default), alloy graphite saturation $C_{\text{C,sat}}(T, P, w_{\text{S}}, w_{\text{Ni}}, w_{\text{Si}})$ follows [Tsuno et al. (2018)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) with silicon suppression ([Li et al., 2016](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), and alloy nitrogen solubility $C_{\text{N,sat}}(T, P, w_{\text{S}})$ follows [Speelmanns et al. (2018)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), while sulfur and hydrogen caps remain $3.65 \times 10^5\text{ ppmw}$ and $1.0 \times 10^4\text{ ppmw}$ (fixed caps of $7.0 \times 10^4\text{ ppmw}$ C and $4.0 \times 10^4\text{ ppmw}$ N apply when `dynamic_saturation_caps = false`).
The solver iterates $\text{S}$, $\text{C}$, $\text{N}$, and $\text{H}$ to mutual consistency over four saturation regimes (unconstrained, metal-saturated, silicate-saturated, and dual-saturated recorded in `METAL_SILICATE_CAP_WARNING_COUNTER`).

**Strict Mass Conservation via Mirrored Writes.**
Kinetic relaxation with rate $\alpha_{\text{eq}} \in [0, 1]$ updates metal concentration by $\Delta C_{i,\text{met}} = \alpha_{\text{eq}} (C_{i,\text{met}}^{\text{eq}} - C_{i,\text{met}})$ and mirrors the transfer into silicate bulk concentration:

$$\Delta C_{i,\text{sil\_bulk}} = -\Delta C_{i,\text{met}} \left(\frac{m_{\text{met}}}{m_{\text{sil}}}\right)$$

This mirrored update conserves whole-marker elemental mass to machine precision ($< 10^{-12}$) in all saturation regimes.

**Dynamic Sulfur Density Feedback.**

$$\rho_{\text{metal}}(w_{\text{S}}) = 7020.0 - 5050.0 \, w_{\text{S}} \quad [\text{kg m}^{-3}]$$

---

## 3. Benchmark Validation

![Metal-Silicate Volatile Partitioning and Core Geochemistry Benchmark](../../assets/core_geochemistry_benchmark.png)

*Figure 1: Class C (Analytical / Empirical Reference Formulation): Metal-silicate volatile partitioning and core geochemistry benchmark generated by `benchmarks/generate_core_geochemistry_benchmarks.py` and verified against `test/test_core_volatile_partitioning.jl`. (a) Oxygen fugacity sensitivity of calibrated partition coefficients $D_i^{\text{met/sil}}$ over $\Delta\text{IW} \in [-4, 0]$ at $T = 1800\text{ K}$, $P = 0.1\text{ GPa}$, and $w_{\text{S}} = 0.05$, showing dry versus hydrous ($0.8\text{ wt}\% \text{ H}_2\text{O}$) carbon turnover and the positive redox slope of nitrogen. (b) Suppression of carbon $D_{\text{C}}$ relative to nitrogen $D_{\text{N}}$ over $w_{\text{S}} \in [0, 0.31]$ at $\Delta\text{IW} = -2$ and $1800\text{ K}$, driving $D_{\text{C}} / D_{\text{N}}$ from $8.9$ down to $0.22$ up to the Fe-FeS eutectic. (c) Temperature sensitivity from $1400\text{ K}$ to $2400\text{ K}$ at $\Delta\text{IW} = -2.0$ and $w_{\text{S}} = 0.10$, contrasting low-pressure ($0.1\text{ GPa}$) lithophile hydrogen with high-pressure ($30\text{ GPa}$) siderophile hydrogen. (d) Predicted core carbon versus nitrogen concentrations for $\Delta\text{IW} \in [-2.5, -1.2]$ in sulfur-rich ($w_{\text{S}} = 0.23$) and moderate-sulfur ($w_{\text{S}} = 0.08$) precursors compared against magmatic iron meteorite groups IIAB, IIIAB, IVA, and IVB. (e) Scaled core volatile delivery timeline during differentiation of an $R = 50\text{ km}$ planetesimal. (f) Closed-system zero-dimensional equilibrium core share combined with illustrative prescribed degassed fractions of the non-core inventory.*

### Analysis of Benchmark Results

1. **Redox Sensitivity and Speciation Turnover (Panel a)**: Carbon, nitrogen, sulfur, and hydrogen respond differently to oxygen fugacity. Anhydrous carbon decreases monotonically as $\Delta\text{IW}$ increases from $-4$ to $0$, whereas hydrous carbon ($0.8\text{ wt}\% \text{ H}_2\text{O}$) turns over below $\Delta\text{IW} \approx -2.5$ as reduced $\text{CH}_4$ species stabilize in the silicate melt ([Li et al., 2016](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)). Nitrogen displays the opposite slope ($+0.47 \, \Delta\text{IW}$), falling from $D_{\text{N}} \approx 332$ at $\Delta\text{IW} = 0$ to $D_{\text{N}} \approx 4.3$ at $\Delta\text{IW} = -4$ (at $w_{\text{S}} = 0.05$) as nitride ($\text{N}^{3-}$) dissolves in reduced silicate melt ([Shi et al., 2022](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)). Hydrogen remains lithophile ($D_{\text{H}} \approx 0.016\text{ to }0.16$) at $0.1\text{ GPa}$.
2. **Sulfur Suppression and C/N Inversion (Panel b)**: At $1800\text{ K}$ and $\Delta\text{IW} = -2.0$, dissolved sulfur suppresses $D_{\text{C}}$ from $399$ in sulfur-free iron down to $3.46$ at the Fe-FeS eutectic ($w_{\text{S}} = 0.31$), while $D_{\text{N}}$ declines more gently from $44.7$ to $15.5$. Consequently, $D_{\text{C}} / D_{\text{N}}$ drops from $8.9$ at $w_{\text{S}} = 0$, through unity near $w_{\text{S}} \approx 0.25$, down to $0.22$ at $w_{\text{S}} = 0.31$, explaining sub-chondritic $\text{C}/\text{N}$ in sulfur-rich planetesimal cores.
3. **Thermal and Pressure Sensitivity (Panel c)**: Both $D_{\text{C}}$ and $D_{\text{N}}$ decrease with increasing temperature at $0.1\text{ GPa}$, whereas $D_{\text{H}}$ increases with temperature and shifts by more than two orders of magnitude from lithophile ($D_{\text{H}} \approx 0.01\text{ to }0.23$ at $0.1\text{ GPa}$) to strongly siderophile ($D_{\text{H}} \approx 10\text{ to }13$ at $30\text{ GPa}$; [Tagawa et al., 2021](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).
4. **Iron Meteorite Geochemical Matching (Panel d)**: Coupled equilibrium tracks over $\Delta\text{IW} \in [-2.5, -1.2]$ reproduce the IIAB and IIIAB iron meteorite fields. High alloy sulfur ($w_{\text{S}} = 0.23$) suppresses core carbon into the IIAB range while preserving $15\text{ to }25\text{ ppmw}$ nitrogen, whereas moderate alloy sulfur ($w_{\text{S}} = 0.08$) shifts core carbon upward into the IIIAB field.
5. **Core Segregation Dynamics (Panel e)**: Metal-hosted volatiles accumulate in the central core during runaway segregation ($t \approx 1.05\text{ to }1.6\text{ Ma}$), respecting the coupled [Tsuno et al. (2018)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) and [Speelmanns et al. (2018)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) alloy solubility ceilings at each step.
6. **Closed-System Reservoir Allocation (Panel f)**: In a zero-dimensional closed-system equilibrium calculation at $x_{\text{met}} \approx 0.095$ and $w_{\text{S,core}} \approx 0.22$, $D_i$ and $x_{\text{met}}$ assign $82\%$ of sulfur, $86\%$ of carbon, $77\%$ of nitrogen, and $0.3\%$ of hydrogen to the metallic core. Applying prescribed degassed fractions (`5%` S, `45%` C, `35%` N, `22%` H) to the remaining non-core inventory illustrates mantle retention versus surface loss; full time-dependent 2-D planetesimal budgets with partial melting and self-consistent degassing are validated in [Volatile Transport, Partitioning, Degassing, and Escape](../../validation/volatile_transport.md).

---

## 4. Source Code Architecture

| Component | Source File | Functions & Structs |
|:---|:---|:---|
| Configuration Schema | `src/config.jl` | `MetalPartitionConfig`, `validate_config` |
| Partition & Saturation Thermodynamics | `src/physics/metal_partitioning.jl` | `compute_metal_silicate_partition_coefficient`, `compute_metal_silicate_partition_coefficients`, `compute_alloy_carbon_saturation_ppmw`, `compute_alloy_nitrogen_saturation_ppmw` |
| Marker Phase Equilibration | `src/physics/metal_partitioning.jl` | `equilibrate_metal_silicate_volatiles!`, `get_metal_silicate_cap_warning_count`, `reset_metal_silicate_cap_warning_count!` |
| Core Inventory Integration | `src/physics/metal_partitioning.jl` | `compute_core_volatile_budgets` |
| Marker Arrays & Properties | `src/particles.jl` | `setup_marker_metal_volatile_properties`, `compute_marker_properties!`, `replenish_markers!` |
| Advective Transport | `src/numerics/segregation.jl` | `apply_metal_segregation!` |
| Simulation Integration | `src/simulation/loop.jl`, `src/simulation/checkpoint.jl` | Caching, equilibration calls, and checkpoint configuration loading |

---

## 5. Validation and Provenance Summary

| Attribute | Specification |
|:---|:---|
| **Target Physics / Diagnostic** | Calibrated siderophile volatile partitioning ($D_i^{\text{met/sil}}$ for H, C, N, S), sulfur suppression of carbon, dynamic alloy saturation ceilings, and iron meteorite field matching |
| **Reference Standard** | [Li et al. (2016)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al. (2019a)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al. (2019b)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al. (2021a)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al. (2021b)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Chi et al. (2014)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Blanchard et al. (2022)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Shi et al. (2022)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Tagawa et al. (2021)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Malavergne et al. (2019)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Clesi et al. (2018)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Boujibar et al. (2014)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Suer et al. (2017)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Tsuno et al. (2018)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Speelmanns et al. (2018)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) |
| **Figure Provenance** | Class C (Analytical / Empirical Reference Formulation) |
| **Generating Script** | `benchmarks/generate_core_geochemistry_benchmarks.py` |
| **Automated Verification Test** | `test/test_core_volatile_partitioning.jl`, `test/test_redox_metal.jl`, `test/test_validation_volatile_transport.jl` |
| **Quantitative Tolerance** | Mass balance closed to $< 10^{-12}$; alloy saturation caps match formulas to $< 10^{-6}$; $D_i$ checked inside experimental anchor brackets and by sign and monotonicity |

---

## 6. Verification Test Suite

The metal-silicate volatile partitioning engine is verified in `test/test_core_volatile_partitioning.jl`:

- **Calibrated Partitioning Thermodynamics:** Checks temperature, pressure, redox, melt polymerization ($\text{NBO/T}$), melt water ($w_{\text{H}_2\text{O}}$), alloy nickel, and alloy sulfur sensitivities for all 11 calibrated models of H, C, N, and S, including reference anchor evaluations at $T = 1873\text{ K}$ and $T = 2000\text{ K}$.
- **Dynamic Alloy Solubility Ceilings:** Verifies graphite saturation (`compute_alloy_carbon_saturation_ppmw`; [Tsuno et al., 2018](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) and alloy nitrogen solubility (`compute_alloy_nitrogen_saturation_ppmw`; [Speelmanns et al., 2018](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) against sulfur, nickel, silicon, pressure, and temperature variations.
- **Coupled Fixed-Point Mass Conservation:** Confirms strict whole-marker elemental mass conservation to machine precision ($< 10^{-12}$) and self-consistent alloy sulfur and carbon coupling in all four saturation regimes.

---

## 7. References

Full bibliographic entries and verified DOIs for all works cited on this page appear in [Bibliography and Citations](../bibliography.md).
