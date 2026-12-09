# Metal-Silicate Volatile Partitioning and Core Geochemistry

This page lists the calibrated equations that `Erebus.jl` evaluates to split hydrogen, carbon, nitrogen, and sulfur between liquid iron alloy and silicate melt, and plots what those laws predict.
The split sets how much of each volatile element the sinking metal carries into a differentiating core.
Section 2 gives the default and selectable partition coefficient formulas $D_i^{\text{met/sil}}$, the alloy solubility ceilings, the mass-conserving exchange in the melt frame, and the sulfur effect on alloy density; conservative advective transport with sinking metal is explained in [Iron Core Formation and Metal Segregation](../../explanations/core_formation.md).
Section 3 compares the laws with compiled magmatic iron meteorite compositions, and Sections 5 and 6 summarize the automated tests and tolerances.

---

## 1. Physical Motivation

Volatile elements (hydrogen, carbon, nitrogen, and sulfur) control the atmospheric budget, internal oxidation state, and volatile distribution of differentiated rocky bodies.
During early planetesimal differentiation, metallic iron-nickel-sulfur liquids separate from coexisting silicate melts.
Siderophile (iron-loving) and chalcophile (sulfur-loving) volatiles dissolve into the descending metallic liquid and enter the planetesimal core.

Magmatic iron meteorites sample the metallic cores of differentiated planetesimals formed within the first few million years of Solar System history ([Goldstein et al., 2009](../bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).
Compiled measurements of core nitrogen ([Grewal et al., 2021a](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2022](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) and reconstructed parent-core carbon and sulfur ([Hirschmann et al., 2021](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2022](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) span distinct volatile regimes:

1. **Group IID**: Moderate core sulfur ($w_{\text{S}} \approx 7\text{ wt}\%$), elevated carbon ($190\text{ to }1100\text{ ppmw}$), and high nitrogen ($24\text{ to }32\text{ ppmw}$).
2. **Group IIIAB**: Intermediate core sulfur ($w_{\text{S}} \approx 12\text{ wt}\%$), moderate carbon ($64\text{ to }230\text{ ppmw}$), and elevated nitrogen ($15\text{ to }36\text{ ppmw}$).
3. **Group IIAB**: High core sulfur ($w_{\text{S}} \approx 17\text{ wt}\%$), moderate carbon ($\sim 170\text{ ppmw}$, plotted over $110\text{ to }240\text{ ppmw}$), and $8\text{ to }17\text{ ppmw}$ nitrogen.
4. **Group IVA**: Lower core sulfur ($w_{\text{S}} \approx 6\text{ wt}\%$), broad carbon depletion ($4\text{ to }610\text{ ppmw}$, interquartile core estimates $15\text{ to }320\text{ ppmw}$), and strong nitrogen depletion ($0.5\text{ to }5\text{ ppmw}$).
5. **Group IVB**: Refractory and sulfur-poor ($w_{\text{S}} \approx 0\text{ wt}\%$), with low carbon ($11\text{ to }210\text{ ppmw}$) and ultra-low nitrogen ($0.6\text{ to }1.0\text{ ppmw}$) indicating volatile-depleted precursors or open-system degassing.

Interpreting these groups requires calibrated partition laws that capture dissolved alloy sulfur, silicon, nickel, and carbon interactions, silicate melt polymerization ($\text{NBO/T}$), dissolved melt water, and opposing redox slopes between carbon and reduced nitride species.

---

## 2. Theoretical Formulation

The explanation page [Iron Core Formation and Metal Segregation](../../explanations/core_formation.md) describes how metal-silicate partitioning couples to normative accessory minerals and drift-flux segregation.
This section lists every partition and solubility equation evaluated in `src/physics/metal_partitioning.jl`.
Julia entry points accept pressure in Pa and temperature $T$ in K, while the empirical regression equations below write $P$ in GPa.
All models clamp the final mass partition coefficient to $[D_{\min}, D_{\max}]$ (defaults $10^{-4}$ and $10^{5}$) and support `:constant` (`D_H_const`, `D_C_const`, `D_N_const`, `D_S_const`).

**Nernst Partition Coefficient ($D_i^{\text{met/sil}}$).**

$$D_i^{\text{met/sil}} = \frac{C_i^{\text{metal}}}{C_i^{\text{silicate}}}$$

**Closed Alloy and Silicate $\text{FeO}$ State.**
At given $(T, \Delta\text{IW}, w_{\text{S}}, w_{\text{Ni}}, w_{\text{C}})$, alloy silicon mole fraction follows $\log_{10} x_{\text{Si},0} = \log_{10}(0.45) + 1.30 - 13500 / T - \Delta\text{IW}$ clamped to $[0, 0.25]$ ([Tagawa et al., 2021](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), non-iron mass fractions are scaled when needed so $w_{\text{Fe}} \ge 0.01$ and $\sum_j w_j = 1$, and silicate $\text{FeO}$ mole fraction follows $X_{\text{FeO,mol}} = \text{clamp}((x_{\text{Fe}} / 1.5) 10^{0.5 \Delta\text{IW}}, 10^{-6}, 0.45)$ ([Holzheid et al., 1997](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) converted to $X_{\text{FeO,wt}\%}$ with $M_{\text{FeO}} = 0.071844\text{ kg mol}^{-1}$ and $M_{\text{sil}} = 0.060\text{ kg mol}^{-1}$.

**Carbon Partitioning (`model_carbon`, default `:li2016`; [Li et al., 2016](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2019a](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).**

$$\log_{10} D_{\text{C,ox}} = \frac{2920}{T} + \frac{115 P}{T} - 0.66 \, \text{NBO/T} - 0.15 \, \Delta\text{IW} - 0.17 \, X_{\text{H}_2\text{O}} - 2.9 \, x_{\text{Ni}} + 2.26$$

$$\log_{10} D_{\text{C,red}} = 0.19 \, \Delta\text{IW} - \Phi(X_{\text{H}_2\text{O}}) - 2.6 \, x_{\text{Si}} + 4.0, \quad \Delta_{\text{S}} = -\frac{0.0050}{\ln 10} (100 \, w_{\text{S}})^2$$

$$\log_{10} D_{\text{C}} = -\frac{1}{4} \log_{10}\!\left(10^{-4 \log_{10} D_{\text{C,ox}}} + 10^{-4 \log_{10} D_{\text{C,red}}}\right) + \Delta_{\text{S}} + \Delta_{\text{NH}}$$

Here $X_{\text{H}_2\text{O}}$ is molar water fraction in silicate melt, $\Phi(X_{\text{H}_2\text{O}}) = 26.9 \, X_{\text{H}_2\text{O}}$ for $X_{\text{H}_2\text{O}} \le 0.050$ and $26.9 \times 0.050 \, [1 + \ln(X_{\text{H}_2\text{O}} / 0.050)]$ above $0.050$, and $\Delta_{\text{NH}} = 0$ unless `non_henrian_carbon = true`.

!!! details "Selectable carbon options (`:chi2014`, `:blanchard2022`, `non_henrian_carbon`)"
    - **`:chi2014`** ([Chi et al., 2014](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), Eq. 9, $1\text{ to }3\text{ GPa}$, dry oxidized carbonate domain) evaluates $\log_{10} f_{\text{O}_2,\text{IW}}(T, P) = (6.54106 + 0.0012324 P) + (-28163.6 + 546.32 P - 1.13412 P^2 + 0.0019274 P^3) / T$ ([Campbell et al., 2009](../bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)), $\ln f_{\text{O}_2} = \ln(10)(\log_{10} f_{\text{O}_2,\text{IW}} + \Delta\text{IW})$, and $\ln D_{\text{C},0} = -33511 / T + 1357 P / T - 0.596 \ln f_{\text{O}_2} - 1.182 \, \text{NBO/T} + 4.15 \ln(1 - x_{\text{Ni}}) + 13.38$, setting $\log_{10} D_{\text{C}} = \ln D_{\text{C},0} / \ln(10) + \Delta_{\text{S}} + \Delta_{\text{NH}}$.
    - **`:blanchard2022`** ([Blanchard et al., 2022](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), Eqs. 4 and 5, $1\text{ to }71\text{ GPa}$ deep magma oceans) combines divalent and tetravalent silicate carbon branches $l_2 = 0.30 + 3822 / T - 0.50 \, \Delta\text{IW}$ and $l_4 = -1.00 + 4842 / T + 31 P / T - \Delta\text{IW}$ in harmonic sum $\log_{10} D_{\text{C},0} = -\log_{10}(10^{-l_2} + 10^{-l_4}) + \log_{10}(M_{\text{sil}} / M_{\text{alloy}})$, plus $\Delta_{\text{S}} + \Delta_{\text{NH}}$.
    - **`non_henrian_carbon = true`** ([Grewal et al., 2021b](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), carbon-undersaturated Fe-Ni-S cores) adds $\Delta_{\text{NH}} = 0.60 \log_{10}\!\big(\text{clamp}(\max(w_{\text{C}}, 5 \times 10^{-4}) / \max(w_{\text{C,sat}}, 5 \times 10^{-4}), 0.02, 1.0)\big)$ using graphite saturation $w_{\text{C,sat}} = 10^{-6} C_{\text{C,sat}}$.

**Nitrogen Partitioning (`model_nitrogen`, default `:shi2022`; [Shi et al., 2022](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).**

$$\log_{10} D_{\text{N}} = -0.38 + \frac{3370}{T} + \frac{75 P}{T} + 0.56 \, \text{NBO/T} + 0.47 \, \Delta\text{IW} + 1.97 \log_{10}(1 - x_{\text{S}}) + 5.73 \log_{10}(1 - x_{\text{C}}) + 3.88 \log_{10}(1 - x_{\text{Ni}}) + 5.52 \log_{10}(1 - x_{\text{Si}})$$

!!! details "Selectable nitrogen options (`:grewal2021`, `:grewal2019b`)"
    - **`:grewal2021`** ([Grewal et al., 2021a](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), Table S5, graphite-undersaturated embryos, $1\text{ to }10\text{ GPa}$, $w_{\text{C}}$ capped at $6.5\text{ wt}\%$ inside $\ln(100 - 100 w_{\text{C}})$): with $L_{\text{S}} = \ln\!\big(\max(100(1 - w_{\text{S}}), 1)\big)$, $L_{\text{Si}} = \ln\!\big(\max(100(1 - w_{\text{Si}}), 1)\big)$, and $L_{\text{C}} = \ln\!\big(100 - \min(100 w_{\text{C}}, 6.5)\big)$, $\ln D_{\text{N}} = 7775.00 + 9325.77 / T + 343.55 L_{\text{S}} - 37.66 L_{\text{S}}^2 - 0.11 L_{\text{Si}}^2 - 3790.92 L_{\text{C}} + 419.53 L_{\text{C}}^2 + 0.69 \, \text{NBO/T} + 1.43 \ln X_{\text{FeO,wt}\%}$.
    - **`:grewal2019b`** ([Grewal et al., 2019b](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), Eq. 13, graphite-saturated melts, $1\text{ to }7\text{ GPa}$): $\ln D_{\text{N}} = -1415.40 + 5816.24 / T + 166.14 P / T + 343.44 L_{\text{S}} - 38.36 L_{\text{S}}^2 + 139.52 L_{\text{Si}} + 0.82 \, \text{NBO/T} + 1.13 \ln X_{\text{FeO,wt}\%}$.

**Hydrogen Partitioning (`model_hydrogen`, default `:tagawa2021`; [Tagawa et al., 2021](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Dasgupta et al., 2024](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).**

$$\log_{10} D_{\text{H}} = 0.692 - \frac{4590}{T} + \frac{141 P}{T} - 0.25 \, \Delta\text{IW} + \log_{10}\!\left(\frac{M_{\text{sil}}}{M_{\text{alloy}}}\right)$$

!!! details "Selectable hydrogen options (`:malavergne2019`, `:clesi2018`)"
    - **`:malavergne2019`** ([Malavergne et al., 2019](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), Eq. 1, $1\text{ to }20\text{ GPa}$, redox term floored at $\Delta\text{IW} = -2.5$): $\log_{10} D_{\text{H}} = -4260 / T + 180 P / T - 0.50 \max(\Delta\text{IW}, -2.5)$.
    - **`:clesi2018`** ([Clesi et al., 2018](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), Eqs. 2 to 4 and Table S3, $1\text{ to }20\text{ GPa}$, melt water floored at $w_{\text{H}_2\text{O,eff}} = \max(w_{\text{H}_2\text{O}}, 0.05)\text{ wt}\%$): evaluates $\log_{10} K_{\text{H}} = -1815 / T + 231 P / T + 2.64$, Wagner alloy interaction $\log_{10} f_{\text{H}} = (1865.15 / T)(-0.116 w_{\text{Ni}} + 2.6 w_{\text{Si}} + 1.74 w_{\text{S}} + 6.5 w_{\text{C}})$, molecular melt hydrogen $X_{\text{H}_2,\text{mol}\%} = 100 X_{\text{H}_2\text{O}} / (1 + 10^{0.5(\Delta\text{IW} + 1.5)})$, and $\log_{10} D_{\text{H}} = \log_{10} K_{\text{H}} - \log_{10} f_{\text{H}} + 0.5 \log_{10} X_{\text{H}_2,\text{mol}\%} - \log_{10} C_{\text{H,sil,ppmw}}$.

**Sulfur Partitioning (`model_sulfur`, default `:boujibar2014`; [Boujibar et al., 2014](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).**

$$\log_{10} D_{\text{S}} = \frac{405}{T} + \frac{136 P}{T} + \log_{10} X_{\text{FeO,wt}\%} - \log_{10} C_{\text{S}} + 32 l_{\text{Si}} + 181 l_{\text{Si}}^2 + 305 l_{\text{Si}}^3 + 30.2 \log_{10}(1 - w_{\text{C}}) + 1.13 \log_{10}\!\big(\max(1 - w_{\text{Fe}}, 0.03)\big) + 10.7 \log_{10}(1 - w_{\text{Ni}}) - 3.72$$

Here $\log_{10} C_{\text{S}} = -5.498 + 3.15 \, X_{\text{FeO,mol}}$ is peridotite sulfide capacity ([Haughton et al., 1974](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), $l_{\text{Si}} = \log_{10}(1 - w_{\text{Si}})$, and the $0.03$ floor regularizes $1 - w_{\text{Fe}}$ in synthetic trace-solute pure iron ($w_{\text{Ni}} + w_{\text{S}} + w_{\text{C}} + w_{\text{Si}} < 0.03$; inactive at the default $w_{\text{Ni}} = 0.05$).

!!! details "Selectable sulfur option (`:suer2017`)"
    - **`:suer2017`** ([Suer et al., 2017](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), Eq. 7 and Table 3, $1\text{ to }91\text{ GPa}$): $\log_{10} D_{\text{S}} = -3.50 + 3000 / T + 33 P / T + \log_{10} X_{\text{FeO,mol}} - \log_{10} C_{\text{S}} + 32 \log_{10}(1 - x_{\text{Si}}) + 14 \log_{10}(1 - x_{\text{C}})$.

**Coupled Melt-Frame Phase Equilibration and Dynamic Saturation Ceilings.**
Metal-silicate partitioning equilibrates liquid metal against molten silicate with $C_{i,\text{sil\_melt}} = C_{i,\text{sil\_bulk}} / F_{\text{melt}}$.
For total volatile mass $M_{i,\text{tot}} = m_{\text{sil}} C_{i,\text{sil\_bulk}} + m_{\text{met}} C_{i,\text{met}}$ with $m_{\text{met}} = X_{\text{fe,bulk}} \rho_{\text{metal}}$, unconstrained equilibrium concentrations satisfy:

$$C_{i,\text{sil\_melt}}^{\text{eq}} = \frac{M_{i,\text{tot}}}{m_{\text{sil}} F_{\text{melt,eff}} + m_{\text{met}} D_i}, \quad C_{i,\text{met}}^{\text{eq}} = D_i \, C_{i,\text{sil\_melt}}^{\text{eq}}, \quad C_{i,\text{sil\_bulk}}^{\text{eq}} = F_{\text{melt}} \, C_{i,\text{sil\_melt}}^{\text{eq}}$$

Here $F_{\text{melt,eff}} = \max(F_{\text{melt}}, 10^{-4})$ prevents division by zero at incipient melting.
With `dynamic_saturation_caps = true` (default), alloy graphite saturation $C_{\text{C,sat}}(T, P, w_{\text{S}}, w_{\text{Ni}}, w_{\text{Si}})$ follows [Tsuno et al. (2018)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) with silicon suppression ([Li et al., 2016](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), and alloy nitrogen solubility $C_{\text{N,sat}}(T, P, w_{\text{S}})$ follows [Speelmanns et al. (2018)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), while sulfur and hydrogen caps remain $3.65 \times 10^5\text{ ppmw}$ and $1.0 \times 10^4\text{ ppmw}$ (fixed caps of $7.0 \times 10^4\text{ ppmw}$ C and $4.0 \times 10^4\text{ ppmw}$ N apply when `dynamic_saturation_caps = false`).
The solver accelerates coupled $(\text{S}, \text{H}, \text{C})$ fixed-point updates by safeguarded secant steps to $< 10^{-13}$ relative residual (logging a warning if the iteration cap is reached) and then evaluates downstream $\text{N}$ over four saturation regimes (unconstrained, metal-saturated, silicate-saturated, and dual-saturated recorded in `METAL_SILICATE_CAP_WARNING_COUNTER`).

**Strict Mass Conservation via Mirrored Writes.**
Kinetic relaxation with rate $\alpha_{\text{eq}} \in [0, 1]$ updates metal concentration by $\Delta C_{i,\text{met}} = \alpha_{\text{eq}} (C_{i,\text{met}}^{\text{eq}} - C_{i,\text{met}})$ and mirrors the transfer into silicate bulk concentration:

$$\Delta C_{i,\text{sil\_bulk}} = -\Delta C_{i,\text{met}} \left(\frac{m_{\text{met}}}{m_{\text{sil}}}\right)$$

This mirrored update conserves whole-marker elemental mass to machine precision ($< 10^{-12}$) in all saturation regimes.

**Dynamic Sulfur Density Feedback.**

$$\rho_{\text{metal}}(w_{\text{S}}) = 7020.0 - 5050.0 \, w_{\text{S}} \quad [\text{kg m}^{-3}]$$

---

## 3. Benchmark Validation

![Metal-Silicate Volatile Partitioning and Core Geochemistry Benchmark](../../assets/core_geochemistry_benchmark.png)

*Figure 1: Metal-silicate volatile partitioning and core geochemistry benchmark drawn by `benchmarks/generate_core_geochemistry_benchmarks.py` from the partition laws above, with point evaluations verified against `Erebus` in `test/test_core_volatile_partitioning.jl`. (a) Oxygen fugacity sensitivity of default partition coefficients $D_i^{\text{met/sil}}$ over $\Delta\text{IW} \in [-4, 0]$ at $T = 1800\text{ K}$, $P = 0.1\text{ GPa}$, and $w_{\text{S}} = 0.05$, showing dry versus hydrous ($0.8\text{ wt}\% \text{ H}_2\text{O}$) carbon turnover and the positive redox slope of nitrogen. (b) Suppression of carbon $D_{\text{C}}$ relative to nitrogen $D_{\text{N}}$ over $w_{\text{S}} \in [0, 0.31]$ at $\Delta\text{IW} = -2$ and $1800\text{ K}$, driving $D_{\text{C}} / D_{\text{N}}$ from $8.93$ down to $0.224$ up to the Fe-FeS eutectic. (c) Temperature sensitivity from $1400\text{ K}$ to $2400\text{ K}$ at $\Delta\text{IW} = -2.0$ and $w_{\text{S}} = 0.10$, contrasting low-pressure ($0.1\text{ GPa}$) lithophile hydrogen with high-pressure ($30\text{ GPa}$) siderophile hydrogen. (d) Closed-system core carbon versus nitrogen trajectories from a single shared volatile-depleted precursor ($65\text{ ppmw}$ bulk C, $9.0\text{ ppmw}$ bulk N) swept over $w_{\text{S}} \in [0.02, 0.35]$ at $\Delta\text{IW} \in \{-1.2, -2.6, -4.2\}$, plotted against compiled magmatic iron meteorite fields IID, IIIAB, IIAB, IVA, and IVB ([Grewal et al., 2022](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)). (e) Scaled core volatile delivery timeline during differentiation of an $R = 50\text{ km}$ planetesimal. (f) Closed-system zero-dimensional equilibrium core share combined with illustrative prescribed degassed fractions of the non-core inventory.*

### Analysis of Benchmark Results

1. **Redox Sensitivity and Speciation Turnover (Panel a)**: Carbon, nitrogen, sulfur, and hydrogen respond differently to oxygen fugacity at $T = 1800\text{ K}$, $P = 0.1\text{ GPa}$, and $w_{\text{S}} = 0.05$. Anhydrous carbon decreases as $\Delta\text{IW}$ increases from $-4$ to $0$, whereas hydrous carbon ($0.8\text{ wt}\% \text{ H}_2\text{O}$) turns over below $\Delta\text{IW} \approx -2.5$ as reduced $\text{CH}_4$ species stabilize in the silicate melt ([Li et al., 2016](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)). Nitrogen displays the opposite slope ($+0.47 \, \Delta\text{IW}$), falling from $D_{\text{N}} \approx 331.9$ at $\Delta\text{IW} = 0$ to $D_{\text{N}} \approx 4.31$ at $\Delta\text{IW} = -4$ as nitride ($\text{N}^{3-}$) dissolves in reduced silicate melt ([Shi et al., 2022](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)). Sulfur rises from $D_{\text{S}} \approx 2.51$ at $\Delta\text{IW} = -4$ to $17.7$ at $\Delta\text{IW} = -2$, while hydrogen stays lithophile ($D_{\text{H}} \approx 0.0523$ at $\Delta\text{IW} = -2$ and $w_{\text{S}} = 0.10$).
2. **Sulfur Suppression and C/N Inversion (Panel b)**: At $1800\text{ K}$, $0.1\text{ GPa}$, and $\Delta\text{IW} = -2.0$, dissolved sulfur suppresses $D_{\text{C}}$ from $398.8$ in sulfur-free iron down to $3.46$ at the Fe-FeS eutectic ($w_{\text{S}} = 0.31$), while $D_{\text{N}}$ declines more gently from $44.7$ to $15.5$. Consequently, $D_{\text{C}} / D_{\text{N}}$ drops from $8.93$ at $w_{\text{S}} = 0$, through unity near $w_{\text{S}} \approx 0.25$, down to $0.224$ at $w_{\text{S}} = 0.31$, consistent with the sub-chondritic $\text{C}/\text{N}$ of sulfur-rich iron meteorite cores.
3. **Thermal and Pressure Sensitivity (Panel c)**: Both $D_{\text{C}}$ and $D_{\text{N}}$ decrease with increasing temperature at $0.1\text{ GPa}$, whereas $D_{\text{H}}$ increases with temperature and shifts by more than two orders of magnitude from lithophile ($0.0523$ at $1800\text{ K}$ and $0.1\text{ GPa}$) to strongly siderophile ($12.9$ at $2400\text{ K}$ and $30\text{ GPa}$; [Tagawa et al., 2021](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).
4. **Shared-Inventory Iron Meteorite Trajectories (Panel d)**: Using one fixed bulk precursor ($65\text{ ppmw}$ C, $9.0\text{ ppmw}$ N, $m_{\text{sil}} / m_{\text{met}} \approx 2.43$), low-to-moderate sulfur ($w_{\text{S}} \lesssim 0.20$) keeps $D_{\text{C}} \gg m_{\text{sil}} / m_{\text{met}}$ so closed-system mass balance places nearly all carbon in the core ($\sim 220\text{ ppmw}$); alloy sulfur shifts core carbon leftward across the IIIAB and IIAB fields only once $w_{\text{S}} \gtrsim 0.22$ lowers $D_{\text{C}}$ toward $m_{\text{sil}} / m_{\text{met}}$. More reducing conditions ($\Delta\text{IW} = -1.2 \to -4.2$) lower $D_{\text{N}}$ and shift core nitrogen downward from the IID/IIIAB range into IIAB, while matching the ultra-low N and depleted C of sulfur-poor IVA and IVB cores additionally requires precursor volatile loss or open-system magma-ocean degassing ([Hirschmann et al., 2021](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2022](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).
5. **Core Segregation Dynamics (Panel e)**: Metal-hosted volatiles accumulate in the central core during runaway segregation ($t \approx 1.05\text{ to }1.6\text{ Ma}$), respecting the coupled [Tsuno et al. (2018)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) and [Speelmanns et al. (2018)](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) alloy solubility ceilings at each step.
6. **Closed-System Reservoir Allocation (Panel f)**: In a zero-dimensional closed-system equilibrium calculation at $x_{\text{met}} \approx 0.095$ and $w_{\text{S,core}} \approx 0.22$, $D_i$ and $x_{\text{met}}$ assign $81.6\%$ ($82\%$) of sulfur, $85.7\%$ ($86\%$) of carbon, $76.7\%$ ($77\%$) of nitrogen, and $0.3\%$ of hydrogen to the metallic core. Applying prescribed degassed fractions (`5%` S, `45%` C, `35%` N, `22%` H) to the remaining non-core inventory illustrates mantle retention versus surface loss; full time-dependent 2-D planetesimal budgets with partial melting and self-consistent degassing are validated in [Volatile Transport, Partitioning, Degassing, and Escape](../../validation/volatile_transport.md).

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
| **Target Physics / Diagnostic** | Calibrated volatile partitioning ($D_i^{\text{met/sil}}$ for H, C, N, S), sulfur suppression of carbon, dynamic alloy saturation ceilings, and magmatic iron meteorite trajectories |
| **Reference Standard** | Primary partition laws, alloy solubility ceilings, and iron meteorite compilations cited in Sections 1 and 2 |
| **Figure Provenance** | Class C (Analytical / Empirical Reference Formulation) |
| **Generating Script** | `benchmarks/generate_core_geochemistry_benchmarks.py` |
| **Automated Verification Test** | `test/test_core_volatile_partitioning.jl`, `test/test_redox_metal.jl`, `test/test_validation_volatile_transport.jl` |
| **Quantitative Tolerance** | Mass balance closed to $< 10^{-12}$; coupled fixed-point idempotence $< 10^{-8}$ over $600$ randomized states; all 11 partition laws pinned to $< 10^{-3}$ at reference points |

---

## 6. Verification Test Suite

The metal-silicate volatile partitioning engine is verified in `test/test_core_volatile_partitioning.jl`:

- **Calibrated Partitioning Thermodynamics:** Pins reference point evaluations (`rtol = 1.0e-3`, including $T = 1800\text{ K}$, $1873\text{ K}$, and $2000\text{ K}$) and checks temperature, pressure, redox, melt polymerization ($\text{NBO/T}$), melt water ($w_{\text{H}_2\text{O}}$), alloy nickel, and alloy sulfur sensitivities across all 11 calibrated models of H, C, N, and S.
- **Dynamic Alloy Solubility Ceilings:** Verifies graphite saturation (`compute_alloy_carbon_saturation_ppmw`; [Tsuno et al., 2018](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) and alloy nitrogen solubility (`compute_alloy_nitrogen_saturation_ppmw`; [Speelmanns et al., 2018](../bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) against sulfur, nickel, silicon, pressure, and temperature variations.
- **Coupled Secant Convergence and Mass Conservation:** Confirms strict whole-marker elemental mass conservation to machine precision ($< 10^{-12}$) and coupled fixed-point idempotence across 600 randomized states spanning all model combinations and saturation regimes.

---

## 7. References

Full bibliographic entries and verified DOIs for all works cited on this page appear in [Bibliography and Citations](../bibliography.md).
