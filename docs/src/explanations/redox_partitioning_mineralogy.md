# Redox, Partitioning & Mineralogy

Oxygen fugacity $f_{\mathrm{O}_2}$, the effective partial pressure of $\mathrm{O_2}$ in $\text{bar}$, measures how oxidizing a rock, melt, or gas is.
It controls how iron, carbon, nitrogen, hydrogen, and sulfur split among metallic alloy, silicate melt, minerals, and escaping gas.
Geochemists express redox state as $\Delta\mathrm{IW}$, the base-10 logarithmic (`dex`) offset from the Iron-Wüstite (IW) mineral buffer ([Frost, 1991](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)).
Illustrative early Solar System reservoirs span more than ten orders of magnitude in $f_{\mathrm{O}_2}$:
- Reduced enstatite precursors lie near $\Delta\mathrm{IW} \approx -7$ to $-4$.
- Ordinary and carbonaceous chondrites span $\Delta\mathrm{IW} \approx -3$ to $0$.
- Oxidized achondritic melts approach the Quartz-Fayalite-Magnetite (QFM) buffer at $\Delta\mathrm{IW} \approx +3$ to $+5$.

This chapter explains four coupled parts of the model:
- Solid-oxide and graphite-gas buffer curves (`src/redox.jl`).
- Extensive electron tracking during alteration, core segregation, pyrolysis, and venting (`redox.active`, default `false`).
- Default and selectable metal-silicate volatile partition laws (`src/physics/metal_partitioning.jl`).
- Normative accessory minerals (`src/physics/metal_partitioning.jl`) and synthetic cooling-rate and chondrite petrologic-type diagnostics (`src/physics/meteorite_suite.jl`).

Metal percolation, hindered Stokes settling, and dynamic alloy ceilings appear in [Iron Core Formation and Metal Segregation](core_formation.md).
Parameter defaults and bounds appear in [Configuration Schema](../reference/config_schema.md#redox).

---

## Solid-Oxide and Graphite-Gas Oxygen Fugacity Buffers

### Linear Solid-Oxide Buffer Calibrations

Coexisting mineral pairs buffer intensive oxygen fugacity $f_{\mathrm{O}_2}$ in $\text{bar}$ along linear inverse-temperature curves shifted by pressure.
In `log10_fo2_of_buffer`, seven solid-oxide equilibria follow calibrations from [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation), [O'Neill (1988)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation), and [Campbell et al. (2009)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation):

$$\log_{10} f_{\mathrm{O}_2} = \frac{A}{T} + B + C\frac{P_\mathrm{bar} - 1}{T}$$

Here $T > 0$ is temperature in $\text{K}$ and $P_\mathrm{bar} = 10^{-5} P$ is pressure in $\text{bar}$ from input $P \ge 0$ in $\text{Pa}$.
Non-positive $T$, negative $P$, or non-finite inputs throw `DomainError`, and unknown buffer symbols throw `ArgumentError`.

| Buffer Symbol | Equilibrium Reaction | $A$ [K] | $B$ [-] | $C$ [K/bar] | Calibration Source |
|:---|:---|:---|:---|:---|:---|
| `:IW` | $2\,\mathrm{Fe} + \mathrm{O_2} \rightleftharpoons 2\,\mathrm{FeO}$ | $-28164.0$ | $6.541$ | $0.0$ | [O'Neill (1988)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation); [Campbell et al. (2009)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |
| `:IW_Frost` | $2\,\mathrm{Fe} + \mathrm{O_2} \rightleftharpoons 2\,\mathrm{FeO}$ | $-27489.0$ | $6.702$ | $0.055$ | [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) Table 1 |
| `:QFM` | $3\,\mathrm{Fe_2SiO_4} + \mathrm{O_2} \rightleftharpoons 2\,\mathrm{Fe_3O_4} + 3\,\mathrm{SiO_2}$ | $-25096.3$ | $8.735$ | $0.110$ | [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |
| `:NNO` | $2\,\mathrm{Ni} + \mathrm{O_2} \rightleftharpoons 2\,\mathrm{NiO}$ | $-24930.0$ | $9.360$ | $0.046$ | [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |
| `:MH` | $4\,\mathrm{Fe_3O_4} + \mathrm{O_2} \rightleftharpoons 6\,\mathrm{Fe_2O_3}$ | $-25497.5$ | $14.330$ | $0.019$ | [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |
| `:WM` | $6\,\mathrm{Fe}_{1-x}\mathrm{O} + \mathrm{O_2} \rightleftharpoons 2\,\mathrm{Fe_3O_4}$ | $-32807.0$ | $13.012$ | $0.083$ | [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |
| `:QIF` | $2\,\mathrm{Fe} + \mathrm{SiO_2} + \mathrm{O_2} \rightleftharpoons \mathrm{Fe_2SiO_4}$ | $-29435.7$ | $7.391$ | $0.044$ | [Frost (1991)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) |

The symbols above name Nickel-Nickel Oxide (`NNO`), Magnetite-Hematite (`MH`), Wüstite-Magnetite (`WM`), and Quartz-Iron-Fayalite (`QIF`).
The default `:IW` curve matches `compute_iron_wustite_fO2` and lies $0.643\;\text{dex}$ below `:IW_Frost` at $1400\;\text{K}$ and $1\;\text{bar}$.
At $1\;\text{bar}$, the order $\mathrm{MH > NNO > QFM > WM > IW\_Frost > IW > QIF}$ holds between $843\;\text{K}$ and $1496\;\text{K}$.
Below wüstite stability ($\approx 843\;\text{K}$) the linear `:WM` curve drops under `:IW_Frost`, and above $1496\;\text{K}$ `:IW` crosses below `:QIF` (followed by `:WM` above `:QFM` near $1803\;\text{K}$).

**Where this is checked.** `test/test_redox.jl` and [Redox Buffers](../reference/benchmarks/redox_buffers.md).

### Graphite-Gas (`:CCO`) Inversion and Frame Translation

Elemental graphite coexisting with pure $\mathrm{CO}$-$\mathrm{CO_2}$ gas buffers oxygen fugacity at total pressure $P_\mathrm{bar} = f_\mathrm{CO} + f_{\mathrm{CO_2}}$ ($T \ge 100\;\text{K}$, $P > 0$).
The function `log10_fo2_of_buffer(:CCO, T, P)` inverts the equilibria of [French (1966)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation) and [Holloway et al. (1992)](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation).
It uses $\log_{10} K_\mathrm{CO} = 5785.0/T + 4.545$ ($\mathrm{C + \tfrac{1}{2}O_2 \rightleftharpoons CO}$) and $\log_{10} K_{\mathrm{CO_2}} = 20590.0/T - 0.043$ ($\mathrm{C + O_2 \rightleftharpoons CO_2}$).
Setting $x = \sqrt{f_{\mathrm{O}_2}}$ gives $K_{\mathrm{CO_2}} x^2 + K_\mathrm{CO} x - P_\mathrm{bar} = 0$, solved via the cancellation-free positive root:

$$x = \frac{2 P_\mathrm{bar}}{K_\mathrm{CO} + \sqrt{K_\mathrm{CO}^2 + 4 K_{\mathrm{CO_2}} P_\mathrm{bar}}}, \qquad \log_{10} f_{\mathrm{O}_2} = 2\log_{10} x$$

The helpers `delta_buffer_to_log10_fo2`, `log10_fo2_to_delta_buffer`, and `convert_redox_buffer` translate offsets between any two buffers, closing $\mathrm{IW \to QFM \to NNO \to IW}$ to $< 10^{-12}$.

**Where this is checked.** `test/test_redox.jl` and [Redox Buffers](../reference/benchmarks/redox_buffers.md).

---

## Extensive Electron Accounting and Petrologic Buffer Hierarchy

### Evans Electron Budget and Time-Stepping Marker Coupling

Why track moles of transferable electrons alongside intensive oxygen fugacity?
Intensive $f_{\mathrm{O}_2}$ shifts with temperature or mineral phase changes, whereas the extensive redox budget $RB$ in $\text{mol}\;e^-$ is conserved in closed reactions and additive across phase separation ([Evans, 2012](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)).

The struct `RedoxComponents` stores 16 non-negative molar inventories $n_i$ ($\mathrm{Fe^0, Fe^{2+}, Fe^{3+}, H_2, H_2O, C^0, CO, CO_2, CH_4, Fe_3C, S^{2-}, S_2, SO_2, SO_4^{2-}, P^{3-}, P^{5+}}$).
The functions `compute_redox_budget` and `compute_specific_redox_budget` evaluate total and mass-specific electron budgets for parcel mass $M$ in $\text{kg}$:

$$RB = \sum_i n_i \nu_i, \qquad \nu_i = z_i - z_{\mathrm{ref},i}, \qquad RB_M = \frac{RB}{M}$$

Here $z_i$ is the redox-element valence in species $i$ and $z_{\mathrm{ref},i}$ is its reference valence.
Default `redox.reference = :mantle` picks $(\mathrm{Fe^{2+}, C^0, S^{2-}, H^+, O^{2-}, P^{5+}})$ so ferrous silicates have $RB = 0$; `:crust` picks $(\mathrm{Fe^{3+}, C^{4+}, S^{6+}, H^+, O^{2-}, P^{5+}})$.
Standalone `RedoxComponents` operators (`serpentinize_redox_budget`, `segregate_core_redox_budget`, `vent_gas_redox_budget`) verify exact closed- and open-system electron balance ($< 10^{-12}$), while time-stepping markers (`src/particles.jl`) couple four pathways:
- **Serpentinization (`serpentinization_redox = true`).** Standalone $3\,\mathrm{FeO} + \mathrm{H_2O} \to \mathrm{Fe_3O_4} + \mathrm{H_2}$ gives $\Delta RB = 0$.
  On markers (which store no `nH2_m` array), prograde hydration acts as a one-way oxidation ratchet raising $\mathrm{Fe^{3+}/(Fe^{2+} + Fe^{3+})}$ toward $x_\mathrm{Fe,init} + 0.5 X_W^s$, where $x_\mathrm{Fe,init}$ is `redox.initial_x_ferric = 0.05` and $X_W^s$ is wet silicate molar fraction.
- **Core segregation (`segregation_redox = true`).** Synchronizes marker metallic iron `nFe0_m` with bulk metal volume fraction `Xfe_bulk` without altering silicate $\mathrm{Fe^{3+}/Fe^{2+}}$.
- **Surface venting.** Drains marker carbon gases (`nCO_m`, `nCO2_m`, `nCH4_m`) during pore-fluid venting, satisfying $RB_\mathrm{rock,init} = RB_\mathrm{rock,final} + RB_\mathrm{gas,vented}$.
- **Organic pyrolysis (`pyrolysis_redox = true`).** Decomposing insoluble organic matter ($\mathrm{C^0}$) shifts carbon electrons by $\Delta RB_\mathrm{C} = 2\Delta n_\mathrm{CO} + 4\Delta n_{\mathrm{CO_2}} - 4\Delta n_{\mathrm{CH_4}} = -\Delta RB_\mathrm{rock}$.
  When carbon oxidation ($\Delta RB_\mathrm{C} > 0$) reduces $\mathrm{Fe^{2+}} \to \mathrm{Fe^0}$, `Xfe_bulk` rises toward maximum packing $\phi_\mathrm{pack} = 0.65$, and silicate-hosted concentrations rescale by $(1 - \phi_\mathrm{fe,old})/(1 - \phi_\mathrm{fe,new})$.

**Where this is checked.** `test/test_redox.jl` and `test/test_volatile_mixtures.jl`.

### Multi-Buffer Hierarchy, Oxygen Exchange, and Melt Comproportionation

As core drainage removes metallic iron from a parcel, the buffer that controls $f_{\mathrm{O}_2}$ shifts in sequence.
Iron-Wüstite dominates first, followed by graphite-gas (`:CCO`), and finally the silicate $\mathrm{Fe^{3+}/Fe^{2+}}$ ratio (`local_controlling_buffer`, threshold $10^{-6}$).
For continuous evolution, `local_delta_iw` blends metal, graphite, and silicate offsets inside `[redox.deltaIW_min, redox.deltaIW_max]` (default `[-6.0, 6.0]`):

$$\Delta\mathrm{IW} = w_\mathrm{metal}\Delta\mathrm{IW}_\mathrm{metal} + (1 - w_\mathrm{metal})\Delta\mathrm{IW}_\mathrm{target}, \qquad \Delta\mathrm{IW}_\mathrm{target} = w_\mathrm{gr}\Delta\mathrm{IW}_\mathrm{CCO} + (1 - w_\mathrm{gr})\Delta\mathrm{IW}_\mathrm{silicate}$$

Here $\Delta\mathrm{IW}_\mathrm{metal} = \mathrm{clamp}(2\log_{10} x_\mathrm{FeO}, \Delta\mathrm{IW}_{\min}, \min(0, \Delta\mathrm{IW}_{\max}))$ with $x_\mathrm{FeO} = (n_{\mathrm{Fe^{2+}}} + n_{\mathrm{Fe^{3+}}})/\sum n_\mathrm{Fe}$, and $\Delta\mathrm{IW}_\mathrm{silicate} = 4\log_{10}[(n_{\mathrm{Fe^{3+}}}/n_{\mathrm{Fe^{2+}}})/(x_\mathrm{Fe,init}/(1 - x_\mathrm{Fe,init}))]$.
Weights are $w_\mathrm{metal} = \mathrm{clamp}((n_{\mathrm{Fe^0}}/\sum n_\mathrm{Fe})/10^{-3}, 0, 1)$ and $w_\mathrm{gr} = \mathrm{clamp}(n_{\mathrm{C,gr}} M_\mathrm{C}/w_\mathrm{gr,thresh}, 0, 1)$ (`redox.w_graphite_threshold = 1.0e-6`, $M_\mathrm{C} = 0.012011\;\text{kg/mol}$).
Parcels without iron oxides use $\Delta\mathrm{IW}_\mathrm{CCO}$ when graphite is present, and fall back to $\mathrm{H_2O/H_2}$ gas equilibrium only when metal, iron oxides, and graphite are all absent.

Rock-to-gas oxygen removal $\Delta M_\mathrm{O}$ in $\text{kg}$ (`apply_buffer_oxygen!`, where $\Delta M_\mathrm{O} > 0$ moves oxygen from rock into gas) follows $3\,\mathrm{FeO} + \tfrac{1}{2}\mathrm{O_2} \rightleftharpoons \mathrm{Fe_3O_4}$.
For marker mass $M_k$ and normalized weight $w_k$, specific oxygen loss $\Delta n_{\mathrm{O,spec},k} = (\Delta M_\mathrm{O}/M_\mathrm{O}) w_k / M_k$ reduces $\mathrm{Fe^{3+}}$ to $\mathrm{Fe^{2+}}$ via $\Delta n_{\mathrm{Fe^{3+}}} = -2\Delta n_{\mathrm{O,spec},k}$ and $\Delta n_{\mathrm{Fe^{2+}}} = +2\Delta n_{\mathrm{O,spec},k}$ (`DomainError` if either turns negative).
In molten silicate (melt fraction $F_m > 0$), `equilibrate_melt_redox_fe!` equilibrates $2\,\mathrm{Fe^{3+}} + \mathrm{Fe^0} \rightleftharpoons 3\,\mathrm{Fe^{2+}}$ along $f_{\mathrm{O}_2}^{1/4}$ scaling while conserving iron, oxygen, and $RB$.

**Where this is checked.** `test/test_redox.jl` and `test/test_redox_metal.jl`.

---

## Selectable Partition Regressions and Iron Meteorite Systematics

### Calibrated Partition Suite and Coupled Secant Solver

Liquid metal and silicate melt partition carbon, nitrogen, hydrogen, and sulfur according to $D_i^{\mathrm{met/sil}} = C_i^\mathrm{metal}/C_i^\mathrm{silicate}$ (`metal_partition.active = false` by default).
At $(T, \Delta\mathrm{IW})$ and alloy mass fractions $(w_\mathrm{S}, w_\mathrm{Ni}, w_\mathrm{C})$, alloy silicon mole fraction follows $\log_{10} x_{\mathrm{Si},0} = \log_{10}(0.45) + 1.30 - 13500/T - \Delta\mathrm{IW}$, with $x_{\mathrm{Si},0}$ clamped to $[0, 0.25]$ and zeroed for $\log_{10} x_{\mathrm{Si},0} \le -12$ ([Tagawa et al., 2021](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).
From closed alloy iron mole fraction $x_\mathrm{Fe}$, silicate $\mathrm{FeO}$ mole fraction follows $X_{\mathrm{FeO,mol}} = \mathrm{clamp}((x_\mathrm{Fe}/1.5)10^{0.5\Delta\mathrm{IW}}, 10^{-6}, 0.45)$ ([Holzheid et al., 1997](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)), converted to $X_{\mathrm{FeO,wt}\%}$ via $M_\mathrm{FeO} = 0.071844$ and $M_\mathrm{sil} = 0.060\;\text{kg/mol}$.

Let $P$ denote pressure in $\text{GPa}$ (converted internally from $\text{Pa}$), $x_j$ alloy mole fractions, $M_\mathrm{alloy}$ alloy molar mass, and $\mathrm{NBO/T}$ dimensionless melt polymerization (non-bridging oxygens per tetrahedral cation).
The four default regressions are:
- **Carbon (`:li2016`).** Documented in [Iron Core Formation and Metal Segregation](core_formation.md) ([Li et al., 2016](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2019a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).
- **Nitrogen (`:shi2022`).** [Shi et al. (2022)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), equation below.
- **Hydrogen (`:tagawa2021`).** [Tagawa et al. (2021)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) and [Dasgupta et al. (2024)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry), second equation below.
- **Sulfur (`:boujibar2014`).** [Boujibar et al. (2014)](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry) with sulfide capacity $\log_{10} C_\mathrm{S} = -5.498 + 3.15 X_{\mathrm{FeO,mol}}$ ([Haughton et al., 1974](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) and $l_\mathrm{Si} = \log_{10}(1 - w_\mathrm{Si})$, third equation below.

$$\log_{10} D_\mathrm{N} = -0.38 + \frac{3370}{T} + \frac{75 P}{T} + 0.56\,\mathrm{NBO/T} + 0.47\Delta\mathrm{IW} + 1.97\log_{10}(1 - x_\mathrm{S}) + 5.73\log_{10}(1 - x_\mathrm{C}) + 3.88\log_{10}(1 - x_\mathrm{Ni}) + 5.52\log_{10}(1 - x_\mathrm{Si})$$

$$\log_{10} D_\mathrm{H} = 0.692 - \frac{4590}{T} + \frac{141 P}{T} - 0.25\Delta\mathrm{IW} + \log_{10}\!\left(\frac{M_\mathrm{sil}}{M_\mathrm{alloy}}\right)$$

$$\log_{10} D_\mathrm{S} = \frac{405}{T} + \frac{136 P}{T} + \log_{10} X_{\mathrm{FeO,wt}\%} - \log_{10} C_\mathrm{S} + 32 l_\mathrm{Si} + 181 l_\mathrm{Si}^2 + 305 l_\mathrm{Si}^3 + 30.2\log_{10}(1 - w_\mathrm{C}) + 1.13\log_{10}\max(1 - w_\mathrm{Fe}, 0.03) + 10.7\log_{10}(1 - w_\mathrm{Ni}) - 3.72$$

Every model clamps final $D_i$ to `[metal_partition.D_min, metal_partition.D_max]` $= [10^{-4}, 10^5]$, or uses `:constant` (`D_H_const`, `D_C_const`, `D_N_const`, `D_S_const`).

!!! details "Selectable partition calibrations (`:chi2014`, `:blanchard2022`, `non_henrian_carbon`, `:grewal2021`, `:grewal2019b`, `:malavergne2019`, `:clesi2018`, `:suer2017`)"
    - **`:chi2014` (C, $1$ to $3\;\text{GPa}$; [Chi et al., 2014](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).** Evaluates $\log_{10} f_{\mathrm{O_2,IW}} = 6.54106 + 0.0012324 P + (-28163.6 + 546.32 P - 1.13412 P^2 + 0.0019274 P^3)/T$ ([Campbell et al., 2009](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)), $\ln f_{\mathrm{O}_2} = \ln(10)(\log_{10} f_{\mathrm{O_2,IW}} + \Delta\mathrm{IW})$, and $\ln D_{\mathrm{C},0} = -33511/T + 1357 P/T - 0.596\ln f_{\mathrm{O}_2} - 1.182\,\mathrm{NBO/T} + 4.15\ln(1 - x_\mathrm{Ni}) + 13.38$, plus $\Delta_\mathrm{S} + \Delta_\mathrm{NH}$.
    - **`:blanchard2022` (C, $1$ to $71\;\text{GPa}$; [Blanchard et al., 2022](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).** Combines $l_2 = 0.30 + 3822/T - 0.50\Delta\mathrm{IW}$ and $l_4 = -1.00 + 4842/T + 31 P/T - \Delta\mathrm{IW}$ as $\log_{10} D_\mathrm{C} = -\log_{10}(10^{-l_2} + 10^{-l_4}) + \log_{10}(M_\mathrm{sil}/M_\mathrm{alloy}) + \Delta_\mathrm{S} + \Delta_\mathrm{NH}$, with $\Delta_\mathrm{S} = -(0.0050/\ln 10)(100 w_\mathrm{S})^2$.
    - **Boolean `non_henrian_carbon = true` ([Grewal et al., 2021b](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).** Adds $\Delta_\mathrm{NH} = 0.60\log_{10}\mathrm{clamp}(\max(w_\mathrm{C}, 5\times 10^{-4})/\max(w_\mathrm{C,sat}, 5\times 10^{-4}), 0.02, 1.0)$.
    - **`:grewal2021` (N, $1$ to $10\;\text{GPa}$ C-undersaturated; [Grewal et al., 2021a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).** With $L_\mathrm{S} = \ln\max(100(1 - w_\mathrm{S}), 1)$, $L_\mathrm{Si} = \ln\max(100(1 - w_\mathrm{Si}), 1)$, and $L_\mathrm{C} = \ln(100 - \min(100 w_\mathrm{C}, 6.5))$, evaluates $\ln D_\mathrm{N} = 7775.00 + 9325.77/T + 343.55 L_\mathrm{S} - 37.66 L_\mathrm{S}^2 - 0.11 L_\mathrm{Si}^2 - 3790.92 L_\mathrm{C} + 419.53 L_\mathrm{C}^2 + 0.69\,\mathrm{NBO/T} + 1.43\ln X_{\mathrm{FeO,wt}\%}$.
    - **`:grewal2019b` (N, $1$ to $7\;\text{GPa}$ graphite-saturated; [Grewal et al., 2019b](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).** Evaluates $\ln D_\mathrm{N} = -1415.40 + 5816.24/T + 166.14 P/T + 343.44 L_\mathrm{S} - 38.36 L_\mathrm{S}^2 + 139.52 L_\mathrm{Si} + 0.82\,\mathrm{NBO/T} + 1.13\ln X_{\mathrm{FeO,wt}\%}$.
    - **`:malavergne2019` (H, $1$ to $20\;\text{GPa}$; [Malavergne et al., 2019](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).** Evaluates $\log_{10} D_\mathrm{H} = -4260/T + 180 P/T - 0.50\max(\Delta\mathrm{IW}, -2.5)$.
    - **`:clesi2018` (H, $1$ to $20\;\text{GPa}$; [Clesi et al., 2018](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).** With $w_{\mathrm{H_2O,eff}} = \max(w_{\mathrm{H_2O}}, 0.05)\;\text{wt}\%$, evaluates $\log_{10} K_\mathrm{H} = -1815/T + 231 P/T + 2.64$, Wagner term $\log_{10} f_\mathrm{H} = (1865.15/T)(-0.116 w_\mathrm{Ni} + 2.6 w_\mathrm{Si} + 1.74 w_\mathrm{S} + 6.5 w_\mathrm{C})$, $X_{\mathrm{H_2,mol}\%} = 100 X_{\mathrm{H_2O}}/(1 + 10^{0.5\mathrm{clamp}(\Delta\mathrm{IW}+1.5,-20,20)})$, and $\log_{10} D_\mathrm{H} = \log_{10} K_\mathrm{H} - \log_{10} f_\mathrm{H} + 0.5\log_{10} X_{\mathrm{H_2,mol}\%} - \log_{10} C_{\mathrm{H,sil,ppmw}}$.
    - **`:suer2017` (S, $1$ to $91\;\text{GPa}$; [Suer et al., 2017](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).** Evaluates $\log_{10} D_\mathrm{S} = -3.50 + 3000/T + 33 P/T + \log_{10} X_{\mathrm{FeO,mol}} - \log_{10} C_\mathrm{S} + 32\log_{10}(1 - x_\mathrm{Si}) + 14\log_{10}(1 - x_\mathrm{C})$.

In `equilibrate_metal_silicate_volatiles!`, coupled $(\mathrm{S, H, C})$ fixed-point iterations converge by safeguarded secant steps to $< 10^{-13}$ relative residual.
Downstream $\mathrm{C}$ and $\mathrm{N}$ then evaluate over unconstrained, metal-saturated, silicate-saturated, and dual-saturated regimes.

**Where this is checked.** `test/test_core_volatile_partitioning.jl`, [Core Geochemistry](../reference/benchmarks/core_geochemistry.md), and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Differentiating-planetesimal-core-partitioning-and-magma-ocean-outgassing).

### Sulfur Suppression and Magmatic Iron Meteorite Systematics

Opposing redox slopes of carbon and nitrogen combine with alloy sulfur exclusion to fractionate core $\mathrm{C/N}$ ratios.
At dry reference state $T = 1800\;\text{K}$, $P = 0.1\;\text{GPa}$, $\Delta\mathrm{IW} = -2.0$, $\mathrm{NBO/T} = 2.2$, $w_\mathrm{Ni} = 0.05$, and $w_\mathrm{C} = 0.005$, raising $w_\mathrm{S}$ from $0$ to $0.31$ suppresses $D_\mathrm{C}$ ([Li et al., 2016](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2019a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) far more strongly than $D_\mathrm{N}$ ([Shi et al., 2022](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).
The ratio $D_\mathrm{C}/D_\mathrm{N}$ drops from $8.93$ down to $0.224$, passing unity near $w_\mathrm{S} \approx 0.25$.

Compiled magmatic iron meteorite measurements ([Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Grewal et al., 2021a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Hirschmann et al., 2021](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2022](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) span five meteorite groups:
- **Group `IID` ($w_\mathrm{S} \approx 7\;\text{wt}\%$).** Retains $190$ to $1100\;\text{ppmw}$ carbon and $24$ to $32\;\text{ppmw}$ nitrogen.
- **Group `IIIAB` ($w_\mathrm{S} \approx 12\;\text{wt}\%$).** Holds $64$ to $230\;\text{ppmw}$ carbon and $15$ to $36\;\text{ppmw}$ nitrogen.
- **Group `IIAB` ($w_\mathrm{S} \approx 17\;\text{wt}\%$).** Shows stronger sulfur exclusion, with $\sim 170\;\text{ppmw}$ carbon and $8$ to $17\;\text{ppmw}$ nitrogen.
- **Groups `IVA` ($w_\mathrm{S} \approx 6\;\text{wt}\%$) and `IVB` ($w_\mathrm{S} \approx 0\;\text{wt}\%$).** Hold $0.5$ to $5\;\text{ppmw}$ and $0.6$ to $1.0\;\text{ppmw}$ nitrogen, requiring precursor devolatilization or magma-ocean outgassing.

**Where this is checked.** `test/test_core_volatile_partitioning.jl` and [Core Geochemistry](../reference/benchmarks/core_geochemistry.md).

---

## Normative Accessory Mineralogy and Synthetic Meteorite Diagnostics

### Sequential Sub-Eutectic Stoichiometry and Regional Regimes

Below the alloy eutectic $T_\mathrm{eutectic}$ (`phase_tracking.T_eutectic = 1213.0 K`, `phase_tracking.active = false` by default), dissolved S, P, N, and C exsolve into accessory minerals ([Chabot and Drake, 1999](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).
The function `compute_normative_mineral_assemblage` requires $\sum w_\mathrm{volatiles} \le 1$ (`DomainError` otherwise) and consumes metallic iron sequentially using atomic masses from `src/constants.jl`:
1. **Troilite ($\mathrm{FeS}$).** Consumes iron first with mass factor $w_\mathrm{troilite} = (1 + M_\mathrm{Fe}/M_\mathrm{S})w_\mathrm{S} \approx 2.7419\,w_\mathrm{S}$.
2. **Schreibersite ($(\mathrm{Fe}_{1-x}\mathrm{Ni}_x)_3\mathrm{P}$).** Uses `schreibersite_ni_frac` ($x = 0.25$) and `bulk_P_ppm` ($1000\;\text{ppmw}$), giving $w_\mathrm{schreibersite} \approx 6.478\,w_\mathrm{P}$.
3. **Nitrides (`nitride_mode`).** Selects `:roaldite` ($\mathrm{Fe_4N}$, default, $16.948\,w_\mathrm{N}$), `:carlsbergite` ($\mathrm{CrN}$, $4.712\,w_\mathrm{N}$), or `:osbornite` ($\mathrm{TiN}$, $4.417\,w_\mathrm{N}$).
4. **Cohenite ($\mathrm{Fe_3C}$) and graphite ($\mathrm{C}$).** Forms $w_\mathrm{cohenite} \approx 14.948\,\min(w_\mathrm{C}, w_{\mathrm{C},\max})$ up to `cohenite_carbide_max = 0.0667` and remaining iron, leaving excess carbon as graphite and unreacted metal as Fe-Ni matrix.

Over $[T_\mathrm{eutectic}, T_\mathrm{eutectic} + \Delta T_\mathrm{transition}]$ (`dT_transition = 50.0 K`), solid modes scale by $F_\mathrm{solid}(T) = \mathrm{clamp}(1 - (T - T_\mathrm{eutectic})/\Delta T_\mathrm{transition}, 0, 1)$.
The function `compute_regional_mineral_modes` integrates 3-D marker volumes $V_m = A_m(2r_m)$ over core ($r/R_\mathrm{planet} \le \texttt{r\_core\_norm} = 0.50$), mantle ($0.50 < r/R_\mathrm{planet} \le \texttt{r\_mantle\_norm} = 0.85$), and crust ($> 0.85$).
Using molten alloy share of core metal $f_\mathrm{molten,core}$, core share of total metal $f_\mathrm{metal,core}$, and solid accessory (troilite + schreibersite + cohenite) share of crust metal $f_\mathrm{solid,crust}$, it classifies:
- **Magmatic differentiated (`IIAB, IIIAB, IVA, IVB, IC`; [Scott, 1972](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).** Requires $f_\mathrm{molten,core} \ge 0.80$, $f_\mathrm{metal,core} \ge 0.40$, and $f_\mathrm{solid,crust} \le 0.005$.
- **Primitive incomplete (`IAB` subgroups and winonaites; [Benedix et al., 1998](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Benedix et al., 2000](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Wasson and Kallemeyn, 2002](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).** Requires $f_\mathrm{molten,core} \le 0.60$ and $f_\mathrm{solid,crust} \ge 0.01$.
- **Transitional restites (`ureilite` metal, `IIICD`, Tombigbee River; [Buchwald, 1975](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Goodrich et al., 2004](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).** Spans intermediate states.

**Known limit.** Bulk phosphorus is spatially uniform (`bulk_P_ppm`), and all solid accessory phases share the linear dissolution window $\Delta T_\mathrm{transition}$.

**Where this is checked.** `test/test_normative_accessory_minerals.jl` and [Mineral Assemblages](../reference/benchmarks/mineral_assemblages.md).

### Metallographic Cooling Rates and Chondrite Petrologic Types

Post-processing diagnostics in `src/physics/meteorite_suite.jl` convert radial thermal histories into synthetic meteorite observables (`generate_synthetic_meteorite_suite`).
The function `compute_cooling_rate` measures $-\mathrm{d}T/\mathrm{d}t$ in $\text{K/Myr}$ or $\text{K/yr}$ at the first post-peak crossing of Ni-in-taenite closure $T_\mathrm{closure} = 773.15\;\text{K}$ ([Yang and Goldstein, 2006](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology), or `NaN` if uncrossed).
At depth $d \in [0, R]$ and diffusivity $\kappa$, `compute_conductive_cooling_rate` evaluates $(\pi^2\kappa\Delta T/R^2)\sqrt{1/\mathrm{clamp}(d/R, 0.05, 1)}$.
The helper `compute_metallographic_cooling_rate_proxy` maps cooling rate $\dot{T}_{773}$ onto central-taenite nickel $\mathrm{clamp}(25 - 5\log_{10}\max(\dot{T}_{773}, 10^{-4}), 10, 45)\;\text{wt}\%$.

From peak temperature $T_\mathrm{peak}$ in $\text{K}$, peak silicate melt fraction $F_\mathrm{melt,peak} \in [0, 1]$, and retained water $X_\mathrm{water} \in [0, 1]$, `classify_petrologic_type` applies thresholds motivated by [Van Schmus and Wood (1967)](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology) and [Huss et al. (2006)](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology):
- **Differentiated and partially melted.** `:achondrite` for $F_\mathrm{melt,peak} > 0.50$; `:primitive_achondrite` for $0.10 < F_\mathrm{melt,peak} \le 0.50$.
- **Aqueously altered chondrites ($F_\mathrm{melt,peak} \le 0.10$).** `Type 1` for $T_\mathrm{peak} < 420\;\text{K}$ and $X_\mathrm{water} > 0.05$; `Type 2` for $T_\mathrm{peak} < 550\;\text{K}$ and $X_\mathrm{water} > 0.01$.
- **Thermally metamorphosed chondrites ($F_\mathrm{melt,peak} \le 0.10$).** `Type 3` ($< 873.15\;\text{K}$), `Type 4` ($[873.15, 973.15)\;\text{K}$), `Type 5` ($[973.15, 1073.15)\;\text{K}$), `Type 6` ($[1073.15, 1223.15)\;\text{K}$), and `Type 7` ($\ge 1223.15\;\text{K}$).

**Where this is checked.** `test/test_meteorite_suite.jl`.
