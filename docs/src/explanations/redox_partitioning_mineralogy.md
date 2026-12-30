# Redox, Partitioning & Mineralogy

Oxygen fugacity, the effective partial pressure of $\mathrm{O_2}$ in bar, measures how oxidizing or reducing a rock, melt, or gas is.
It governs how iron, carbon, nitrogen, hydrogen, and sulfur divide among metallic core liquid, silicate magma, solid minerals, and escaping gas.
Geochemists report oxygen fugacity relative to the Iron-Wüstite (IW) mineral equilibrium in base-10 logarithmic units ($\Delta\mathrm{IW}$; [Frost, 1991](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)).
Early Solar System and planetary reservoirs span more than ten orders of magnitude on this scale:
- Reduced enstatite chondrite precursors form around 4 to 7 log units below IW.
- Ordinary and carbonaceous chondrites cluster from 3 log units below IW up to IW.
- Oxidized planetary basalts reach the Quartz-Fayalite-Magnetite (QFM) buffer near 3 to 4 log units above IW.

This chapter covers the following processes.
- Mineral-oxide and graphite-gas oxygen fugacity reference curves.
- Extensive electron tracking during hydration, core segregation, organic pyrolysis, and venting.
- [Heat from aluminium when iron reacts](#Heat-from-aluminium-when-iron-reacts).
- [Aluminium in added rock](#Aluminium-in-added-rock).
- Metal-silicate volatile partitioning laws and sulfur-driven fractionation in iron meteorites.
- Sub-eutectic accessory mineral crystallization and synthetic meteorite cooling diagnostics.
- Ternary non-sulfide iron redox diagnostics separating sulfide-bound iron from oxidizable iron.

Physical metal percolation and droplet settling appear in [Iron Core Formation and Metal Segregation](core_formation.md).
Configuration keys and default values appear in [Configuration Schema](../reference/config_schema.md#redox).

---

## Solid-Oxide and Graphite-Gas Oxygen Fugacity Buffers

### Linear Solid-Oxide Buffer Calibrations

Coexisting mineral pairs pin oxygen fugacity along smooth temperature curves shifted slightly by pressure ([O'Neill, 1988](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation); [Frost, 1991](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation); [Campbell et al., 2009](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)):

$$\log_{10} f_{\mathrm{O}_2} = \frac{A}{T} + B + C\frac{P_\mathrm{bar} - 1}{T}$$

Here $f_{\mathrm{O}_2}$ is oxygen fugacity in bar, $T$ is temperature in K, $P_\mathrm{bar}$ is total pressure in bar, and $A$, $B$, and $C$ are thermodynamic reaction constants for each mineral pair.

| Buffer | Mineral reaction | $A$ [K] | $B$ [-] | $C$ [K/bar] | Source |
|:---|:---|:---|:---|:---|:---|
| `:IW` | Iron + oxygen $\rightleftharpoons$ wustite | -28164.0 | 6.541 | 0.0 | [O'Neill (1988)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation); [Campbell et al. (2009)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |
| `:IW_Frost` | Iron + oxygen $\rightleftharpoons$ wustite | -27489.0 | 6.702 | 0.055 | [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |
| `:QFM` | Fayalite + oxygen $\rightleftharpoons$ magnetite + quartz | -25096.3 | 8.735 | 0.110 | [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |
| `:NNO` | Nickel + oxygen $\rightleftharpoons$ bunsenite | -24930.0 | 9.360 | 0.046 | [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |
| `:MH` | Magnetite + oxygen $\rightleftharpoons$ hematite | -25497.5 | 14.330 | 0.019 | [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |
| `:WM` | Non-stoichiometric wustite + oxygen $\rightleftharpoons$ magnetite | -32807.0 | 13.012 | 0.083 | [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |
| `:QIF` | Iron + quartz + oxygen $\rightleftharpoons$ fayalite | -29435.7 | 7.391 | 0.044 | [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |

Between 843 K and 1496 K at 1 bar, these seven equilibria stay ordered from most oxidizing to most reducing as Magnetite-Hematite, Nickel-Nickel Oxide, Quartz-Fayalite-Magnetite, Wüstite-Magnetite, Frost IW, default IW, and Quartz-Iron-Fayalite.
Outside that temperature window, the linear curves cross because of differing reaction slopes and low-temperature oxide stability limits (such as wüstite disproportionating below 843 K).

!!! details "Stoichiometric reactions, curve crossings, and input validation"
    In `src/redox.jl`, `log10_fo2_of_buffer` converts input pressure $P \ge 0$ in Pa to $P_\mathrm{bar} = 10^{-5} P$, throwing `DomainError` for $T \le 0$, $P < 0$, or non-finite inputs and `ArgumentError` for unknown symbols.
    Stoichiometries are $2\,\mathrm{Fe} + \mathrm{O_2} \rightleftharpoons 2\,\mathrm{FeO}$ (`:IW`, `:IW_Frost`), $3\,\mathrm{Fe_2SiO_4} + \mathrm{O_2} \rightleftharpoons 2\,\mathrm{Fe_3O_4} + 3\,\mathrm{SiO_2}$ (`:QFM`), $2\,\mathrm{Ni} + \mathrm{O_2} \rightleftharpoons 2\,\mathrm{NiO}$ (`:NNO`), $4\,\mathrm{Fe_3O_4} + \mathrm{O_2} \rightleftharpoons 6\,\mathrm{Fe_2O_3}$ (`:MH`), $6\,\mathrm{Fe}_{1-x}\mathrm{O} + \mathrm{O_2} \rightleftharpoons 2\,\mathrm{Fe_3O_4}$ (`:WM`), and $2\,\mathrm{Fe} + \mathrm{SiO_2} + \mathrm{O_2} \rightleftharpoons \mathrm{Fe_2SiO_4}$ (`:QIF`).
    Default `:IW` matches `compute_iron_wustite_fO2` and lies 0.643 dex below `:IW_Frost` at 1400 K and 1 bar; at 1 bar, `:WM` drops below `:IW_Frost` below 843 K, `:IW` crosses below `:QIF` above 1496 K, and `:WM` crosses `:QFM` near 1803 K.

**Where this is checked.** `test/test_redox.jl`.

### Graphite-Gas Equilibrium and Buffer Translation

In carbon-rich rocks lacking free metallic iron, solid graphite coexisting with a pure $\mathrm{CO}$ and $\mathrm{CO_2}$ gas phase sets an upper ceiling on oxygen fugacity known as the graphite-gas (`:CCO`) buffer ([French, 1966](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation); [Holloway et al., 1992](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)).
Because total gas pressure equals the sum of $\mathrm{CO}$ and $\mathrm{CO_2}$ partial pressures, solving the two carbon-oxidation equilibria simultaneously yields a closed quadratic formula for oxygen fugacity at any temperature above 100 K and positive pressure.
Utility translators convert logarithmic redox offsets directly between any pair of solid-oxide or graphite-gas reference frames to machine precision.

!!! details "Cancellation-free `:CCO` root and buffer conversion helpers"
    In `log10_fo2_of_buffer(:CCO, T, P)` ($T \ge 100\;\text{K}$, $P > 0$), $\log_{10} K_\mathrm{CO} = 5785.0/T + 4.545$ and $\log_{10} K_{\mathrm{CO_2}} = 20590.0/T - 0.043$ combine with $P_\mathrm{bar} = f_\mathrm{CO} + f_{\mathrm{CO_2}}$ and $x = \sqrt{f_{\mathrm{O}_2}}$ into $K_{\mathrm{CO_2}} x^2 + K_\mathrm{CO} x - P_\mathrm{bar} = 0$.
    The solver evaluates the cancellation-free positive root $x = 2 P_\mathrm{bar}/(K_\mathrm{CO} + \sqrt{K_\mathrm{CO}^2 + 4 K_{\mathrm{CO_2}} P_\mathrm{bar}})$ and $\log_{10} f_{\mathrm{O}_2} = 2\log_{10} x$.
    Helpers `delta_buffer_to_log10_fo2`, `log10_fo2_to_delta_buffer`, and `convert_redox_buffer` close round-trip frame cycles ($\mathrm{IW \to QFM \to NNO \to IW}$) to $< 10^{-12}$.

**Where this is checked.** `test/test_redox.jl` and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Zero-dimensional-solubility,-graphite-saturation,-and-crossover-escape).

---

## Electron Accounting and Petrologic Buffer Hierarchy

### Extensive Electron Budget and Marker Reaction Pathways

Why track moles of transferable electrons alongside oxygen fugacity?
Oxygen fugacity is an intensive variable that shifts whenever temperature or mineral assemblage changes, whereas the extensive redox budget $RB$ (in moles of electrons relative to a neutral ferrous-silicate reference state) is strictly conserved in closed chemical reactions and adds linearly when phases separate ([Evans, 2012](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)):

$$RB = \sum_i n_i \left(z_i - z_{\mathrm{ref},i}\right)$$

Here $n_i$ is the molar inventory of species $i$, $z_i$ is the valence state of its redox-active element, and $z_{\mathrm{ref},i}$ is that element's reference valence (ferrous $\mathrm{Fe^{2+}}$, elemental $\mathrm{C^0}$, sulfide $\mathrm{S^{2-}}$, proton $\mathrm{H^+}$, oxide $\mathrm{O^{2-}}$, and phosphate $\mathrm{P^{5+}}$ in the default mantle frame).

During a simulation, four physical processes evolve the redox state of rock markers:
- **Serpentinization** oxidizes ferrous iron into magnetite as water hydrates olivine; on markers without a separate trapped-$\mathrm{H_2}$ array, prograde hydration raises the silicate ferric iron share irreversibly as hydration advances.
- **Core segregation** drains metallic iron out of the parcel without changing the ferric-to-ferrous ratio of the remaining silicate matrix.
- **Surface venting** removes mobile carbon monoxide, carbon dioxide, and methane gases into the atmosphere, transferring their electron budget from rock to gas.
- **Organic pyrolysis** decomposes neutral organic carbon into oxidized and reduced carbon gases; whenever net carbon oxidation releases electrons, ferrous silicate iron reduces to metallic iron.

!!! details "16-species `RedoxComponents` struct and marker update rules"
    In `src/redox.jl` (`redox.active = false` by default), `RedoxComponents` tracks 16 molar species ($\mathrm{Fe^0, Fe^{2+}, Fe^{3+}, H_2, H_2O, C^0, CO, CO_2, CH_4, Fe_3C, S^{2-}, S_2, SO_2, SO_4^{2-}, P^{3-}, P^{5+}}$) under `redox.reference = :mantle` or `:crust` ($\mathrm{Fe^{3+}, C^{4+}, S^{6+}}$), with `compute_redox_budget` and `compute_specific_redox_budget` ($RB_M = RB/M$).
    Standalone operators (`serpentinize_redox_budget`, `segregate_core_redox_budget`, `vent_gas_redox_budget`) conserve closed- and open-system $RB$ to $< 10^{-12}$.

    On time-stepping markers (`src/particles.jl`), `serpentinization_redox = true` raises $\mathrm{Fe^{3+}/(Fe^{2+} + Fe^{3+})}$ toward $x_\mathrm{Fe,init} + 0.5 X_W^s$ (`redox.initial_x_ferric = 0.05`, wet silicate fraction $X_W^s$); `segregation_redox = true` synchronizes `nFe0_m` with `Xfe_bulk`; venting satisfies $RB_\mathrm{rock,init} = RB_\mathrm{rock,final} + RB_\mathrm{gas,vented}$; and `pyrolysis_redox = true` balances $\Delta RB_\mathrm{C} = 2\Delta n_\mathrm{CO} + 4\Delta n_{\mathrm{CO_2}} - 4\Delta n_{\mathrm{CH_4}} = -\Delta RB_\mathrm{rock}$, capping reduced metal growth `Xfe_bulk` at $\phi_\mathrm{pack} = 0.65$ and rescaling silicate concentrations by $(1 - \phi_\mathrm{fe,old})/(1 - \phi_\mathrm{fe,new})$.

**Where this is checked.** `test/test_redox.jl` and `test/test_volatile_mixtures.jl`.

### Heat from aluminium when iron reacts

When iron leaves the silicate to form metal, less silicate holds the same aluminium.
Each cubic metre of dry silicate then produces more heat from aluminium-26.
Iron that returns to the silicate dilutes its aluminium.

Erebus tracks this change only when markers store the metal volume fraction.
Any of these settings enables storage in a new run.

- `coreformation.percolation_active`
- `coreformation.settling_active`
- `metal_partition.active`
- `thermodynamics.hr_fe`

The marker field `al26_ratio_m` gives the concentration per dry silicate volume relative to that in the **initial body**.
Call this ratio $r_{\mathrm{Al}}$ and the volume of solid other than metal, without bound water, $V$.
Conservation requires

$$r_{\mathrm{Al,after}} V_{\mathrm{after}} = r_{\mathrm{Al,before}} V_{\mathrm{before}} .$$

The alloy reactions hold the total dry solid volume of a marker constant.
Its mass can change because metal and silicate have different densities.
The ratio scales only the aluminium term in the [decay power](governing_equations.md#Radiogenic-Decay-Kinetics-and-Hydration-Volume-Scaling).
The fixed iron-60 concentrations in metal and silicate can change the iron-60 inventory when their volumes change.

**Known limit.** A pure metal marker has no silicate for melt exchange.
When metal flows between markers, the ratio stays on each marker.
This can change the total inventory if the displaced silicate has a different concentration.

**Restart.** A checkpoint with the liquid metal field `Xfem` retains metal storage even if all four settings are off.
If storage is active and the checkpoint lacks `al26_ratio_m`, the ratio starts at 1 on every marker.
This includes runs that first enable metal storage on restart.
A uniform ratio cannot recover local changes from earlier reactions or accretion.

Keep `coreformation.Xfe_bulk` and `coreformation.rho_metal` unchanged on restart.
Changing either with `--force-restart-config` preserves saved ratios but can change the reference concentration and the power.
The solid densities in `materials.rhosolidm` are compiled constants.
A change to these densities requires recompilation.

**Where this is checked.** See [aluminium conservation](../validation/core_formation.md#Aluminium-stays-in-the-rock-when-iron-reacts) and the [pyrolysis example](../tutorials/planetesimal_differentiation.md#Follow-the-heat-of-a-parcel-when-iron-reacts).

### Aluminium in added rock

When markers store metal, the aluminium concentration of added silicate depends on how much metal arrives with it.
The model [converts the metal volume fractions to mass fractions](governing_equations.md#Radiogenic-Decay-Kinetics-and-Hydration-Volume-Scaling) for both the initial body and the added rock.

CI chondrites contain a mass fraction of iron of $0.182$ in the model.
For a metal mass fraction $w$, the silicate share of the CI material is $s(w)=1-\min(w,0.182)$.
Added rock starts with $r_{\mathrm{Al}}=s(w_{\mathrm{initial}})/s(w_{\mathrm{added}})$.
The limit applies only to the mass fractions in this calculation.

With the default alloy, metal occupies 10% of the added rock by volume and 20% of the initial rock.
Each kilogram of added rock has more silicate to share the same aluminium.
The initial concentration would give the added rock too much heat.

**Where this is checked.** See the [power of added rock](../validation/core_formation.md#Aluminium-stays-in-the-rock-when-iron-reacts).

### Sequential Buffer Hand-Off as Metallic Iron Drains

As core formation removes free metal from a mantle parcel, the mineral equilibrium governing local oxygen fugacity hands off smoothly through three regimes:
1. **Metal-dominated regime.** While free metallic iron remains above trace levels, coexistence of metal and silicate iron oxide pins the parcel near the Iron-Wüstite buffer.
2. **Graphite-buffered regime.** Once metal drains away, any residual solid graphite buffers the parcel along the graphite-gas curve.
3. **Silicate ferric-ferrous regime.** After both metal and graphite are exhausted, the ratio of ferric ($\mathrm{Fe^{3+}}$) to ferrous ($\mathrm{Fe^{2+}}$) iron in the silicate matrix controls oxygen fugacity, with molten silicates equilibrating metallic, ferrous, and ferric iron by homogeneous melt comproportionation.

!!! details "Continuous buffer blending weights, oxygen transfer sign, and melt comproportionation"
    In `src/redox.jl`, `local_controlling_buffer` switches at molar threshold $10^{-6}$, while `local_delta_iw` blends smoothly within `[redox.deltaIW_min, redox.deltaIW_max]` (`[-6.0, 6.0]`):
    $\Delta\mathrm{IW} = w_\mathrm{metal}\Delta\mathrm{IW}_\mathrm{metal} + (1 - w_\mathrm{metal})[w_\mathrm{gr}\Delta\mathrm{IW}_\mathrm{CCO} + (1 - w_\mathrm{gr})\Delta\mathrm{IW}_\mathrm{silicate}]$, using $\Delta\mathrm{IW}_\mathrm{metal} = \mathrm{clamp}(2\log_{10} x_\mathrm{FeO}, \Delta\mathrm{IW}_{\min}, \min(0, \Delta\mathrm{IW}_{\max}))$, $\Delta\mathrm{IW}_\mathrm{silicate} = 4\log_{10}[(n_{\mathrm{Fe^{3+}}}/n_{\mathrm{Fe^{2+}}})/(x_\mathrm{Fe,init}/(1 - x_\mathrm{Fe,init}))]$, $w_\mathrm{metal} = \mathrm{clamp}((n_{\mathrm{Fe^0}}/\sum n_\mathrm{Fe})/10^{-3}, 0, 1)$, and $w_\mathrm{gr} = \mathrm{clamp}(n_{\mathrm{C,gr}} M_\mathrm{C}/w_\mathrm{gr,thresh}, 0, 1)$ (`w_graphite_threshold = 1.0e-6`, $\mathrm{H_2O/H_2}$ fallback when metal, iron oxides, and graphite all vanish).

    In `apply_buffer_oxygen!`, positive $\Delta M_\mathrm{O} > 0$ (kg) denotes rock-to-gas oxygen removal, reducing $\mathrm{Fe^{3+}}$ to $\mathrm{Fe^{2+}}$ via $\Delta n_{\mathrm{Fe^{3+}}} = -2\Delta n_{\mathrm{O,spec},k}$ and $\Delta n_{\mathrm{Fe^{2+}}} = +2\Delta n_{\mathrm{O,spec},k}$ (`DomainError` on depletion).
    For melt fraction $F_m > 0$ in a marker with silicate, `equilibrate_melt_redox_fe` solves $2\,\mathrm{Fe^{3+}} + \mathrm{Fe^0} \rightleftharpoons 3\,\mathrm{Fe^{2+}}$ along $f_{\mathrm{O}_2}^{1/4}$ scaling at constant total iron, oxygen, and $RB$.

**Where this is checked.** `test/test_redox.jl` and `test/test_redox_metal.jl`.

---

## Metal-Silicate Volatile Partitioning and Iron Meteorites

### Calibrated Partition Laws and Coupled Alloy Equilibrium

During core segregation, liquid iron and molten silicate exchange C, N, H, and S according to each element's metal-to-silicate mass partition coefficient $D_i = C_i^\mathrm{metal}/C_i^\mathrm{silicate}$.
Because dissolved light elements interact inside liquid iron, all four coefficients depend nonlinearly on temperature, pressure, oxygen fugacity, melt polymerization, and alloy composition.

| Element | Default calibration | Dominant behavior at planetesimal pressures |
|:---|:---|:---|
| Carbon | [Li et al. (2016)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al. (2019a)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) | Strongly siderophile in sulfur-poor iron, expelled sharply as alloy sulfur rises |
| Nitrogen | [Shi et al. (2022)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) | Siderophile at reference conditions ($D_\mathrm{N} = 389$ at $\Delta\mathrm{IW} = 0$, $44.7$ at $\Delta\mathrm{IW} = -2$), lithophile under ultra-reducing conditions |
| Hydrogen | [Tagawa et al. (2021)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Dasgupta et al. (2024)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) | Lithophile at low pressures ($D_\mathrm{H} \ll 1$), siderophile only in high-pressure cores |
| Sulfur | [Boujibar et al. (2014)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) | Strongly siderophile at planetesimal pressures, setting alloy non-ideality for C and N |

At each step, a coupled fixed-point secant solver converges alloy S, H, and C simultaneously before evaluating C and N partitioning over undersaturated and graphite-saturated regimes.

!!! details "Default and selectable regression equations (`src/physics/metal_partitioning.jl`)"
    With `metal_partition.active = true` (default `false`; [Configuration Schema](../reference/config_schema.md#metal_partition)), alloy silicon uses $\log_{10} x_{\mathrm{Si},0} = \log_{10}(0.45) + 1.30 - 13500/T - \Delta\mathrm{IW}$ ($x_{\mathrm{Si},0} \in [0, 0.25]$, zeroed for $\log_{10} x_{\mathrm{Si},0} \le -12$) and silicate $\mathrm{FeO}$ uses $X_{\mathrm{FeO,mol}} = \mathrm{clamp}((x_\mathrm{Fe}/1.5)10^{0.5\Delta\mathrm{IW}}, 10^{-6}, 0.45)$ ([Holzheid et al., 1997](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); $M_\mathrm{FeO} = 0.071844$, $M_\mathrm{sil} = 0.060\;\text{kg/mol}$).
    For pressure $P$ in GPa, melt polymerization $\mathrm{NBO/T}$, sulfide capacity $\log_{10} C_\mathrm{S} = -5.498 + 3.15 X_{\mathrm{FeO,mol}}$ ([Haughton et al., 1974](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), and $l_\mathrm{Si} = \log_{10}(1 - w_\mathrm{Si})$, the defaults alongside `:li2016` ([Iron Core Formation and Metal Segregation](core_formation.md)) are:
    - **`:shi2022` (N):** $\log_{10} D_\mathrm{N} = -0.38 + 3370/T + 75 P/T + 0.56\,\mathrm{NBO/T} + 0.47\Delta\mathrm{IW} + 1.97\log_{10}(1 - x_\mathrm{S}) + 5.73\log_{10}(1 - x_\mathrm{C}) + 3.88\log_{10}(1 - x_\mathrm{Ni}) + 5.52\log_{10}(1 - x_\mathrm{Si})$.
    - **`:tagawa2021` (H):** $\log_{10} D_\mathrm{H} = 0.692 - 4590/T + 141 P/T - 0.25\Delta\mathrm{IW} + \log_{10}(M_\mathrm{sil}/M_\mathrm{alloy})$.
    - **`:boujibar2014` (S):** $\log_{10} D_\mathrm{S} = 405/T + 136 P/T + \log_{10} X_{\mathrm{FeO,wt}\%} - \log_{10} C_\mathrm{S} + 32 l_\mathrm{Si} + 181 l_\mathrm{Si}^2 + 305 l_\mathrm{Si}^3 + 30.2\log_{10}(1 - w_\mathrm{C}) + 1.13\log_{10}\max(1 - w_\mathrm{Fe}, 0.03) + 10.7\log_{10}(1 - w_\mathrm{Ni}) - 3.72$.

    Selectable alternatives clamp $D_i \in [10^{-4}, 10^5]$ (or `:constant`):
    - **`:chi2014` (C; [Chi et al., 2014](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)):** $\ln D_{\mathrm{C},0} = -33511/T + 1357 P/T - 0.596\ln f_{\mathrm{O}_2} - 1.182\,\mathrm{NBO/T} + 4.15\ln(1 - x_\mathrm{Ni}) + 13.38$ (cubic-$P$ IW curve from [Campbell et al., 2009](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)), plus $\Delta_\mathrm{S} + \Delta_\mathrm{NH}$.
    - **`:blanchard2022` (C; [Blanchard et al., 2022](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)):** $l_2 = 0.30 + 3822/T - 0.50\Delta\mathrm{IW}$ and $l_4 = -1.00 + 4842/T + 31 P/T - \Delta\mathrm{IW}$ combined via $-\log_{10}(10^{-l_2} + 10^{-l_4}) + \log_{10}(M_\mathrm{sil}/M_\mathrm{alloy}) + \Delta_\mathrm{S} + \Delta_\mathrm{NH}$ with $\Delta_\mathrm{S} = -(0.0050/\ln 10)(100 w_\mathrm{S})^2$; `non_henrian_carbon = true` ([Grewal et al., 2021b](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) adds $\Delta_\mathrm{NH} = 0.60\log_{10}\mathrm{clamp}(\max(w_\mathrm{C}, 5\times 10^{-4})/\max(w_\mathrm{C,sat}, 5\times 10^{-4}), 0.02, 1.0)$.
    - **`:grewal2021` & `:grewal2019b` (N; [Grewal et al., 2021a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2019b](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)):** polynomial log-mass interaction regressions for C-undersaturated and graphite-saturated alloys.
    - **`:malavergne2019` & `:clesi2018` (H; [Malavergne et al., 2019](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Clesi et al., 2018](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)):** high-pressure H regressions ($\log_{10} D_\mathrm{H} = -4260/T + 180 P/T - 0.50\max(\Delta\mathrm{IW}, -2.5)$ and Wagner interaction form).
    - **`:suer2017` (S; [Suer et al., 2017](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)):** $\log_{10} D_\mathrm{S} = -3.50 + 3000/T + 33 P/T + \log_{10} X_{\mathrm{FeO,mol}} - \log_{10} C_\mathrm{S} + 32\log_{10}(1 - x_\mathrm{Si}) + 14\log_{10}(1 - x_\mathrm{C})$.
    In `equilibrate_metal_silicate_volatiles!`, safeguarded secant iterations converge coupled $(\mathrm{S, H, C})$ to $< 10^{-13}$.

**Where this is checked.** `test/test_core_volatile_partitioning.jl` and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Differentiating-planetesimal-core-partitioning-and-magma-ocean-outgassing).

### Sulfur Exclusion and Magmatic Iron Meteorite Trends

Opposing redox sensitivities of carbon and nitrogen combine with sulfur exclusion in liquid iron to fractionate core carbon-to-nitrogen ratios across asteroid parent bodies.
As dissolved core sulfur rises from sulfur-free metal up to the Fe-FeS eutectic composition (31 wt % sulfur at 1800 K, 0.1 GPa, and 2 log units below IW), sulfur expels carbon from the metal far more strongly than nitrogen: the $D_\mathrm{C}/D_\mathrm{N}$ ratio drops nearly forty-fold from 8.93 down to 0.224, crossing unity near 25 wt % sulfur.

Measured magmatic iron meteorite groups reflect sulfur exclusion in groups IID, IIIAB, and IIAB, alongside precursor or magma-ocean degassing in volatile-poor IVA and IVB ([Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Grewal et al., 2021a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Hirschmann et al., 2021](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2022](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)):
- **Sulfur-poor to moderate cores (IID near 7 wt % S, IIIAB near 12 wt % S)** preserve hundreds of ppmw carbon alongside 15 to 36 ppmw nitrogen.
- **Sulfur-rich cores (IIAB near 17 wt % S)** show stronger alloy volatile exclusion, lowering retained nitrogen to 8 to 17 ppmw.
- **Volatile-depleted cores (IVA near 6 wt % S, IVB near 0 wt % S)** retain 5 ppmw nitrogen or less, pointing to early precursor degassing or open-system magma-ocean outgassing before core closure.

**Where this is checked.** `test/test_core_volatile_partitioning.jl` and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md).

### Pinned Partition Reference Evaluations

Point evaluations in `test/test_core_volatile_partitioning.jl` pin all eleven partition laws (`rtol = 1.0e-3` from 1800 K to 3500 K across 0.5 to 50 GPa, including 2000 K multi-GPa evaluations, plus the 1873 K and 0.1 MPa [Li et al. (2016)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) basalt carbon canary) alongside reference redox-sulfur points and closed-system core shares.

!!! details "Reference evaluation points (`rtol = 2e-3` to `3e-3`) and closed-system core shares"
    - **Redox slopes at 1800 K, 0.1 GPa, and $w_\mathrm{S} = 0.05$:** `:shi2022` nitrogen drops from $D_\mathrm{N} = 331.9$ (`rtol = 2e-3`) at $\Delta\mathrm{IW} = 0$ down to $4.31$ (`rtol = 3e-3`) at $\Delta\mathrm{IW} = -4$, while `:boujibar2014` sulfur rises from $D_\mathrm{S} = 2.51$ at $\Delta\mathrm{IW} = -4$ to $17.7$ (`rtol = 3e-3`) at $\Delta\mathrm{IW} = -2$.
    - **Sulfur exclusion at 1800 K, 0.1 GPa, and $\Delta\mathrm{IW} = -2$:** over $w_\mathrm{S} \in [0, 0.31]$, `:li2016` carbon falls from $D_\mathrm{C} = 398.8$ to $3.46$ (`rtol = 2e-3`) and `:shi2022` nitrogen falls from $D_\mathrm{N} = 44.7$ to $15.5$ (`rtol = 3e-3`).
    - **Pressure shift of hydrogen (`:tagawa2021` at $\Delta\mathrm{IW} = -2$, $w_\mathrm{S} = 0.10$):** $D_\mathrm{H}$ shifts from lithophile $0.0523$ at 1800 K and 0.1 GPa to siderophile $12.9$ at 2400 K and 30 GPa (`rtol = 3e-3`).
    - **Closed-system core shares (1650 K, 50 MPa, $\Delta\mathrm{IW} = -2$, $x_\mathrm{met} = 0.0953$, $w_\mathrm{S,core} \approx 0.216$):** equilibrium partitioning places $81.6\%$ of sulfur, $85.7\%$ of carbon, and $76.7\%$ of nitrogen (`atol = 0.1`), versus $0.3\%$ of hydrogen (`atol = 0.06`), into the metallic core.

**Where this is checked.** `test/test_core_volatile_partitioning.jl` and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md).

---

## Normative Accessory Mineralogy and Meteorite Diagnostics

### Sub-Eutectic Accessory Minerals and Differentiation Classes

Once a metallic core or mantle metal pocket cools below the Fe-Ni-S eutectic temperature (1213 K by default), dissolved light elements cannot remain in uniform solid solution and exsolve into distinct accessory minerals ([Chabot and Drake, 1999](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).
The normative mineralogy module consumes metallic iron in thermodynamic priority order:
1. **Troilite ($\mathrm{FeS}$)** locks up all dissolved sulfur first.
2. **Schreibersite** binds bulk phosphorus with iron and nickel.
3. **Nitrides** form roaldite ($\mathrm{Fe_4N}$, default), carlsbergite ($\mathrm{CrN}$), or osbornite ($\mathrm{TiN}$).
4. **Cohenite ($\mathrm{Fe_3C}$) and graphite** bind carbon up to the carbide saturation limit, leaving any surplus carbon as free graphite and the remaining metal as Fe-Ni alloy matrix.

Integrating these mineral volumes over the core, mantle, and crust classifies the body into one of three parent-body regimes:
- **Magmatic differentiated cores** (groups IIAB, IIIAB, IVA, IVB, and IC; [Scott, 1972](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).
- **Primitive unsegregated metal** (group IAB and winonaites; [Benedix et al., 1998](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Benedix et al., 2000](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Wasson and Kallemeyn, 2002](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).
- **Transitional partially drained residues** (melt-depleted mantle restites such as ureilite metal and IIICD; [Buchwald, 1975](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Goodrich et al., 2004](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).

!!! details "Stoichiometric mass factors, dissolution window, and regional thresholds"
    With `phase_tracking.active = true` (default `false`, `T_eutectic = 1213.0 K`, `dT_transition = 50.0 K`), `compute_normative_mineral_assemblage` (`DomainError` if $\sum w_\mathrm{volatiles} > 1$) evaluates $w_\mathrm{troilite} \approx 2.7419\,w_\mathrm{S}$, $w_\mathrm{schreibersite} \approx 6.478\,w_\mathrm{P}$ (`schreibersite_ni_frac = 0.25`, `bulk_P_ppm = 1000`, $M_\mathrm{Ni} = 58.6934\;\text{g/mol}$), nitride factor $16.948\,w_\mathrm{N}$ (`:roaldite`), $4.712\,w_\mathrm{N}$ (`:carlsbergite`), or $4.417\,w_\mathrm{N}$ (`:osbornite`), and $w_\mathrm{cohenite} \approx 14.948\,\min(w_\mathrm{C}, w_{\mathrm{C},\max})$ up to `cohenite_carbide_max = 0.0667`, scaled by $F_\mathrm{solid}(T) = \mathrm{clamp}(1 - (T - T_\mathrm{eutectic})/\Delta T_\mathrm{transition}, 0, 1)$.

    Regional integration (`compute_regional_mineral_modes`, 3-D marker volume $A_m \cdot 2r_m$ over core $r/R \le 0.50$, mantle $0.50 < r/R \le 0.85$, crust $> 0.85$) classifies magmatic differentiated bodies ($f_\mathrm{molten,core} \ge 0.80$, $f_\mathrm{metal,core} \ge 0.40$, $f_\mathrm{solid,crust} \le 0.005$), primitive incomplete bodies ($f_\mathrm{molten,core} \le 0.60$, $f_\mathrm{solid,crust} \ge 0.01$), and transitional restites in between.

**Known limit.** Bulk phosphorus is spatially uniform (`bulk_P_ppm`), and all solid accessory phases share one linear eutectic dissolution window.

**Where this is checked.** `test/test_normative_accessory_minerals.jl`.

### Metallographic Cooling Rates and Chondrite Petrologic Types

To compare simulated planetesimal interiors directly against laboratory meteorite measurements, post-processing diagnostics extract metallographic cooling rates and Van Schmus-Wood petrologic types over radial shells.
Metallographic cooling rates measure how fast a cooling parcel crosses the 773.15 K (500 $^\circ\text{C}$) nickel-in-taenite diffusion closure temperature and map that cooling rate onto central-taenite nickel concentrations ([Yang and Goldstein, 2006](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).

Each radial shell also receives a synthetic meteorite classification from its peak temperature, peak silicate melt fraction, and retained water content ([Van Schmus and Wood, 1967](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Huss et al., 2006](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)):
- **Igneous achondrites** where silicate melting exceeds 50 %, and **primitive achondrites** between 10 % and 50 % melt.
- **Aqueously altered chondrites (Types 1 and 2)** where peak melting stays at or below 10 % and low peak temperatures preserve structural water.
- **Thermally metamorphosed chondrites (Types 3 through 7)** spanning progressive dry recrystallization from below 873 K up to 1223 K and above.

!!! details "Cooling-rate proxies and exact petrologic-type temperature boundaries"
    In `src/physics/meteorite_suite.jl` (`generate_synthetic_meteorite_suite`), `compute_cooling_rate` evaluates $-\mathrm{d}T/\mathrm{d}t$ at the first post-peak crossing of $T_\mathrm{closure} = 773.15\;\text{K}$ (`NaN` if uncrossed), `compute_conductive_cooling_rate` evaluates $(\pi^2\kappa\Delta T/R^2)\sqrt{1/\mathrm{clamp}(d/R, 0.05, 1)}$, and `compute_metallographic_cooling_rate_proxy` returns $\mathrm{clamp}(25 - 5\log_{10}\max(\dot{T}_{773}, 10^{-4}), 10, 45)\;\text{wt}\%$ Ni.
    In `classify_petrologic_type`, unmelted shells ($F_\mathrm{melt,peak} \le 0.10$) assign `Type 1` ($T_\mathrm{peak} < 420\;\text{K}$, $X_\mathrm{water} > 0.05$), `Type 2` ($T_\mathrm{peak} < 550\;\text{K}$, $X_\mathrm{water} > 0.01$), `Type 3` ($< 873.15\;\text{K}$), `Type 4` ($[873.15, 973.15)\;\text{K}$), `Type 5` ($[973.15, 1073.15)\;\text{K}$), `Type 6` ($[1073.15, 1223.15)\;\text{K}$), and `Type 7` ($\ge 1223.15\;\text{K}$).

**Where this is checked.** `test/test_meteorite_suite.jl`.


### Ternary Non-Sulfide Iron Redox Diagnostics

During low-temperature aqueous alteration in alkaline reducing fluids, sulfur stays locked in divalent iron sulfides while metallic iron oxidizes into ferrous and ferric phyllosilicates, magnetite, and carbonates ([Grewal and Zhang, 2026](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
A ternary partition splits total iron atoms into three pools whose molar fractions sum to unity ($f_\mathrm{Fe,metal} + f_\mathrm{Fe,sulfide} + f_\mathrm{Fe,ox} = 1$).
Separating stable sulfide iron from the reactive non-sulfide pool ($\mathrm{Fe^0} + \mathrm{Fe_{ox}}$) removes bulk sulfur variations across chondrite groups.
Post-processing helpers evaluate bulk iron valence $V_\mathrm{Fe,bulk} = f_\mathrm{Fe,sulfide} V_\mathrm{sulfide} + f_\mathrm{Fe,ox} V_\mathrm{Fe,ox}$, non-sulfide iron valence $V_\mathrm{Fe}^\mathrm{nS}$, and non-sulfide iron-bound oxygen $O_\mathrm{Fe,nS}$:

$$V_\mathrm{Fe}^\mathrm{nS} = \frac{f_\mathrm{Fe,ox}}{f_\mathrm{Fe,metal} + f_\mathrm{Fe,ox}}\,V_\mathrm{Fe,ox}, \qquad O_\mathrm{Fe,nS} = \left(\frac{V_\mathrm{Fe}^\mathrm{nS}}{2}\right)\left(\frac{\mathrm{Fe}_\mathrm{nS}}{M_\mathrm{Fe}}\right)M_\mathrm{O}$$

Here $V_\mathrm{Fe,ox} \in [2, 3]$ is the mean oxidized iron valence, $V_\mathrm{sulfide}$ is the sulfide iron valence (default 2.0), $\mathrm{Fe}_\mathrm{nS} = (f_\mathrm{Fe,metal} + f_\mathrm{Fe,ox})\,\mathrm{Fe}_\mathrm{bulk}$ is the non-sulfide iron concentration in wt %, and $M_\mathrm{Fe}$ and $M_\mathrm{O}$ are the atomic molar masses of iron and oxygen in kg/mol.
For metal-free CI chondrites and Ryugu samples ($f_\mathrm{Fe,metal} = 0$, pyrrhotite-adjusted $f_\mathrm{Fe,sulfide} = 0.35$, sulfate-corrected $\mathrm{Fe}_\mathrm{bulk} = 20.06\;\text{wt}\%$, and input $V_\mathrm{Fe,ox} = 2.63$), the oxygen budget evaluates to $O_\mathrm{Fe,nS} = 4.91\;\text{wt}\%$, matching the $4.9 \pm 0.1\;\text{wt}\%$ value in Table 1 of [Grewal and Zhang (2026)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation).

!!! details "Renormalized iron-atom fractions and marker mole-pool evaluation"
    In `src/physics/meteorite_suite.jl`, `compute_nonsulfide_iron_redox` checks that iron-atom fractions sum to unity within `1e-6`, renormalizes them before dividing by $f_\mathrm{Fe,metal} + f_\mathrm{Fe,ox} \ge 10^{-9}$, and leaves `V_Fe_nS` invariant to `V_sulfide`.
    Helper `compute_marker_nonsulfide_iron_redox` evaluates ternary fractions and exact non-sulfide valence directly from marker mole pools `(nFe0, nFe2_ox, nFe3_ox, nFe_sulfide)` for any positive non-sulfide mole sum.

**Where this is checked.** `test/test_aqueous_isotope_library.jl`.
