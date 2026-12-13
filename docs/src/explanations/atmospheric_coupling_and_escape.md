# Atmospheres, Degassing & Escape

Once internal heating melts outer silicate shells or vents pore fluids onto a growing embryo, outgassed volatiles interact with nebular gas, infrared radiation, and space escape.
Small planetesimals ($R \lesssim 100\;\text{km}$) have weak gravity.
For water vapor at $200\;\text{K}$ on a $100\;\text{km}$ rocky body, the Jeans escape parameter is $\lambda \approx 0.09 < 1$, so vented gas escapes rapidly by hydrodynamic blow-off.
Larger embryos bind disk gas envelopes, trap outgoing heat behind infrared greenhouse blankets, and fractionate escaping gas mixtures by collisional drag.

This chapter covers three coupled mechanisms:
- Magma-ocean melt-atmosphere volatile partitioning (`src/physics/magma_ocean_degassing.jl`).
- Coupled 1-D C-H-N-O-S reservoir tracking, nebular envelope boil-off, and semi-grey radiative equilibrium (`src/atmosphere.jl`).
- Thermal Jeans effusion, extreme-ultraviolet (XUV) photoevaporation, and multi-species hydrodynamic escape (`src/physics/escape.jl`, `src/atmosphere.jl`).

Melt solubility laws and cold-lid venting appear in [Volatile Solubility & Cold Venting](degassing_and_venting.md).
Configuration defaults appear in [Configuration Schema](../reference/config_schema.md#atmosphere).

---

## Magma-Ocean Degassing and Melt-Atmosphere Partitioning

### Degassing Zone Selection and Dynamic-Flux Extraction

Magma-ocean degassing (`magma_degassing.active`, default `false`) extracts volatiles only from molten silicate markers inside the outer convective shell.
A rock marker (`tm < 3`) enters the degassing zone when radial position satisfies $r_m \ge f_\mathrm{degas} R_\mathrm{planet}$ (`degas_depth_fraction` $= f_\mathrm{degas} = 0.90$, outer $10\%$ of radius) and melt fraction satisfies $F_m \ge F_\mathrm{thresh}$ (`F_melt_threshold = 0.40`, $F_m > 0$).
Solubility laws evaluate at melt-mass-weighted mean temperature $T_\mathrm{melt,mean} = (\sum_m T_m m_{\mathrm{melt},m})/(\sum_m m_{\mathrm{melt},m})$ with $m_{\mathrm{melt},m} = \rho_\mathrm{sil}(1 - X_{\mathrm{fe,bulk},m})V_m F_m$ ($1500.0\;\text{K}$ fallback if melt mass vanishes).

In default `magma_degassing.mode = :dynamic_flux`, `degas_magma_ocean_markers!` evaluates saturation $w_\mathrm{sat}$ in the melt frame at surface pressure (`water_As = 0.40`, `nitrogen_law = :libourel2003`).
Extracted mass fraction $ex$ respects any active floor $w_\mathrm{ret}$ in nominally anhydrous minerals (NAMs) and efficiency $\epsilon_\mathrm{eff} \in (0, 1]$ (`efficiency = 1.0`):

$$ex = \min\!\left(\max(0, w - w_\mathrm{ret}),\,\max\!\left(0,\,\frac{w}{F_m} - w_\mathrm{sat}\right)F_m\epsilon_\mathrm{eff}\right)$$

When `atmosphere.active = false` and `escape.active = true`, degassed rates route directly to the escape integrator so lost gas enters `M_escaped` and retained gas enters `M_atm`.

**Where this is checked.** `test/test_magma_degassing.jl` and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Differentiating-planetesimal-core-partitioning-and-magma-ocean-outgassing).

### Coupled Four-Carrier Newton-Armijo Partitioning

When `magma_degassing.mode = :equilibrium` and `atmosphere.active = true`, `solve_magma_ocean_volatile_partitioning` solves simultaneous H-C-N-S equilibrium between active melt mass $M_\mathrm{melt}$ and the atmosphere.
The four primary unknowns are log partial pressures $u = [\ln p_{\mathrm{H_2O}}, \ln p_{\mathrm{CO_2}}, \ln p_{\mathrm{N_2}}, \ln p_{\mathrm{SO_2}}]$, which determine the six secondary gas pressures ($p_{\mathrm{H_2}}, p_\mathrm{CO}, p_{\mathrm{CH_4}}, p_{\mathrm{NH_3}}, p_{\mathrm{H_2S}}, p_{\mathrm{S_2}}$) at $(T_\mathrm{melt,mean}, \Delta\mathrm{IW})$.

Dalton pressure $P_\mathrm{surf} = \sum_{i=1}^{10} p_i$ maps to species masses $M_{\mathrm{atm},i} = (4\pi R_\mathrm{planet}^2/g) p_i (\mu_i/\bar{\mu})$ with mean molar mass $\bar{\mu} = \sum_i p_i \mu_i / P_\mathrm{surf}$.
Dissolved melt masses $M_{\mathrm{melt},E}(u)$ evaluate directly from physical solubility laws rather than by difference.
Above the graphite-$\mathrm{CO}$-$\mathrm{CO_2}$ (`CCO`) ceiling ([French, 1966](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation); [Holloway et al., 1992](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)), surplus carbon precipitates as solid graphite $M_\mathrm{graphite} = \max(0, M_\mathrm{tot,C} - M_\mathrm{melt,C} - M_\mathrm{atm,C})$ on `markers.groups.redox.nC_graphite_m` (or `markers.groups.volatiles.X_graphite_m`).
Dissolved bulk concentrations write back as $X_i[m] = X_i^\mathrm{melt} F_m[m]$ so markers support both outgassing and ingassing.

Forward-difference Newton-Raphson steps ($\|\Delta u\|_\infty \le 4.0$, up to 30 Armijo halvings) converge normalized elemental residuals $|M_{\mathrm{calc},E} - M_{\mathrm{tot},E}|/(\mathrm{rtol}\,M_{\mathrm{tot},E} + \mathrm{atol}_E) \le 1$ (`rtol = 1e-10`, `atol_E = 1e-12 sum M_tot`).
Non-convergent states fall back to 500 Picard mass-fraction iterations before throwing `ConvergenceError`.

**Where this is checked.** `test/test_magma_degassing.jl` and [Coupled Atmosphere](../reference/benchmarks/coupled_atmosphere.md).

---

## Closed-System Speciation and Nebular Gas Envelopes

### Five-Element Reservoir Tracking and Closed-System Speciation

A 1-D atmosphere must conserve total H, C, N, S, and O mass as cooling and escape shift molecular ratios.
The struct `AtmosphereState` (`src/atmosphere.jl`) tracks five conserved gas elements in `ElementInventory` (summing stoichiometric oxygen in $\mathrm{H_2O, CO, CO_2, SO_2}$), ten molecular species in `SpeciesInventory`, cumulative `escaped` mass, and condensed `m_graphite` (excluded from $P_\mathrm{surf}$).
Surface venting adds mass either stoichiometrically (`volatiles.speciation_active = false`, mapping vented $\mathrm{H_2O, C, N, S}$ to $\mathrm{H_2O, CO_2, N_2, H_2S}$) or via `speciate_vented_volatiles` (`speciation_active = true`).

At each atmospheric step (`atmosphere.active = true`, default `false`), `speciate_closed_system(elem, T_surf, P_surf)` solves oxygen balance $\sum_k O_{\mathrm{species},k}(f_{\mathrm{O}_2}) - M_{\mathrm{O,elem}} = 0$ by 120-step bracketed bisection on $\log_{10} f_{\mathrm{O}_2}$.
Closed-system graphite saturation uses $\log_{10} K_{\mathrm{CO_2}} = 20586/T - 0.039$, which matches the `:CCO` constant $20590/T - 0.043$ at $1000\;\text{K}$.
The `:CCO` constant minus the closed-system constant is $4/T - 0.004\;\text{dex}$, or $-1.33\times 10^{-3}\;\text{dex}$ at $1500\;\text{K}$.
All five elements close within `rtol = max(1e-6, 10*tol)`.
During time-stepping (`equilibrate_atmospheric_speciation!`, `handle_excess_O = true`), oxygen exceeding maximum $\mathrm{H_2O/CO_2/SO_2}$ capacity transfers to `dO_buffer` (rock-to-gas oxygen removal when positive), whereas standalone `handle_excess_O = false` throws `ConvergenceError`.

**Where this is checked.** `test/test_atmosphere.jl`, `test/test_volatile_solubility_hcns.jl`, and [Coupled Atmosphere](../reference/benchmarks/coupled_atmosphere.md).

### Disk Gas Envelope Capture and Hydrodynamic Boil-Off

Massive embryos embedded in a gas disk capture ambient $\mathrm{H_2/He}$ inside $R_\mathrm{cap} = \min(R_B, R_H) = \min(GM/c_s^2, a(M/[3M_\star])^{1/3})$.
When $R_\mathrm{cap} > R_\mathrm{planet}$, integrating isothermal density $\rho(r) = \rho_\mathrm{disk}\exp[(GM/c_s^2)(r^{-1} - R_\mathrm{cap}^{-1})]$ under the shear-recycling cap of [Ormel et al. (2015)](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium) (`atmosphere.f_rec = 0.10`) gives equilibrium bound mass $M_\mathrm{env}^*$:

$$M_\mathrm{env}^* = \min\!\left(\int_{R_\mathrm{planet}}^{R_\mathrm{cap}} 4\pi r^2 \rho(r)\,\mathrm{d}r,\; f_\mathrm{rec}\frac{4\pi}{3}R_\mathrm{cap}^3 \rho_\mathrm{disk}\right), \qquad \dot{M}_\mathrm{boil} = \frac{\max(0, M_\mathrm{env} - M_\mathrm{env}^*)}{\tau_\mathrm{boil}}$$

As disk dispersal lowers $\rho_\mathrm{disk}$, excess envelope mass unbinds over `atmosphere.tau_boil` ($3.15576\times 10^{11}\;\text{s} = 10^4\;\text{yr}$) into `M_escaped`.

**Where this is checked.** `test/test_atmosphere.jl` and [Coupled Atmosphere](../reference/benchmarks/coupled_atmosphere.md).

---

## Semi-Grey Radiative Equilibrium and Thermal Blanketing

How strongly does an outgassed volatile envelope slow conductive cooling of a planetesimal or magma ocean?
Species masses $M_{\mathrm{atm},i}$ with specific infrared opacities $\kappa_i$ (`atmosphere.opacities`, $10^{-2}\;\text{m}^2/\text{kg}$ for $\mathrm{H_2O}$ down to $10^{-5}\;\text{m}^2/\text{kg}$ for $\mathrm{N_2}$ and $\mathrm{H_2}$) build thermal infrared optical depth $\tau_\mathrm{IR}$ and attenuate bare radiative conductance $h_\mathrm{bare}$:

$$\tau_\mathrm{IR} = \frac{1}{4\pi R_\mathrm{planet}^2}\sum_i \kappa_i M_{\mathrm{atm},i}, \qquad h_\mathrm{rad,eff} = \frac{h_\mathrm{bare}}{1 + \frac{3}{4}\tau_\mathrm{IR}}$$

Three `atmosphere.mode` options set equilibrium surface temperature $T_\mathrm{surf,eq} = \max(T_\mathrm{skin,floor}, T_\mathrm{calc})$ (`T_skin_floor = 50.0 K`):
- `:guillot` (default; [Guillot, 2010](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)): evaluates $T^4(\tau_\mathrm{IR}) = \tfrac{3}{4}T_\mathrm{int}^4(\tau_\mathrm{IR} + \tfrac{2}{3}) + \tfrac{3}{4}T_\mathrm{eqm}^4[\tfrac{2}{3} + (\gamma_v\sqrt{3})^{-1} + (\gamma_v/\sqrt{3} - (\gamma_v\sqrt{3})^{-1})e^{-\gamma_v\tau_\mathrm{IR}\sqrt{3}}]$ with visible-to-IR opacity ratio $\gamma_v$ (`atmosphere.gamma_guillot = 0.10`).
  Isotropic ambient runs set $T_\mathrm{eqm}^4 = (1 - A_\mathrm{atm})T_\mathrm{amb}^4$ (`atmosphere.albedo = 0.20`, distinct from airless `disk.albedo = 0.06`; directional stellar calls use $\tfrac{1}{4}(1 - A_\mathrm{atm})T_\mathrm{irr}^4$), recovering skin limit $T^4(0) = \tfrac{1}{2}T_\mathrm{int}^4 + (\tfrac{1}{2} + \tfrac{\sqrt{3}}{4}\gamma_v)T_\mathrm{eqm}^4$.
- `:grey`: $T_\mathrm{calc} = T_\mathrm{amb}(1 + \tfrac{3}{4}\tau_\mathrm{IR})^{1/4}$.
- `:isothermal`: $T_\mathrm{calc} = T_\mathrm{amb}$.

Outward interior heat flux $F_\mathrm{int}$ sets $T_\mathrm{int} = (F_\mathrm{int}/\sigma_\mathrm{SB})^{1/4}$, while $T_\mathrm{surf,eq}$ feeds back into `apply_radiative_surface_boundary!` and sticky-air `prepare_step_ambient!`.

**Where this is checked.** `test/test_atmosphere.jl` and [Coupled Atmosphere](../reference/benchmarks/coupled_atmosphere.md).

---

## Thermal, Photoevaporative, and Multi-Species Escape

### Slow Jeans Effusion and Fast Sound-Speed Blow-Off

Thermal gas escape depends on the ratio of gravitational binding energy to thermal energy at exobase radius $R_\mathrm{exo} \ge R_\mathrm{planet}$.
For molecular mass $m$ at temperature $T_\mathrm{exo}$ (`escape.T_exobase = 200.0 K`, `escape.active = false` by default), escape speed $v_\mathrm{esc} = \sqrt{2GM/R_\mathrm{exo}}$ and thermal speed $v_\mathrm{th} = \sqrt{2 k_B T_\mathrm{exo}/m}$ define the Jeans parameter $\lambda = (v_\mathrm{esc}/v_\mathrm{th})^2 = GMm/(k_B T_\mathrm{exo} R_\mathrm{exo})$ ([Jeans, 1925](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Chamberlain and Hunten, 1987](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).
Above cutoff $\lambda = 100$, escape rate $k_\mathrm{escape} = 0$.
For $2 \le \lambda \le 100$ with scale height $H = k_B T_\mathrm{exo}/(mg)$, kinetic Jeans effusion gives $k_\mathrm{Jeans} = [v_\mathrm{th}/(2\sqrt{\pi}H)](1 + \lambda)e^{-\lambda}$.
When `escape.hydrodynamic = true` (default, adiabatic index $\gamma_\mathrm{ad}$ from `escape.gamma = 1.4`), a $C^1$ cubic smoothstep over $\lambda \in [1, 2]$ blends $k_\mathrm{Jeans}$ into transonic blow-off $k_\mathrm{blowoff} = c_s / R_\mathrm{exo}$ for $\lambda < 1$, where $c_s = \sqrt{\gamma_\mathrm{ad} k_B T_\mathrm{exo}/m}$.

Neutral collision cross-section $\sigma_\mathrm{coll} = 3.0\times 10^{-19}\;\text{m}^2$ caps the escaping exobase column at $M_\mathrm{exo,col} = 4\pi R_\mathrm{exo}^2 m / \sigma_\mathrm{coll}$:

$$\frac{\mathrm{d}M_\mathrm{atm}}{\mathrm{d}t} = \dot{M}_\mathrm{vent} - k_\mathrm{escape}\min\!\left(M_\mathrm{atm},\,M_\mathrm{exo,col}\right), \qquad P_\mathrm{amb,eff} = P_\mathrm{amb} + \frac{M_\mathrm{atm} g}{4\pi R_\mathrm{planet}^2}$$

The function `evolve_atmospheric_species_inventory` integrates this piecewise-linear ODE analytically across thin ($M_\mathrm{atm} \le M_\mathrm{exo,col}$, Taylor-expanded for $k_\mathrm{escape}\Delta t < 10^{-6}$) and thick ($M_\mathrm{atm} > M_\mathrm{exo,col}$) regimes, closing $\Delta M_\mathrm{escaped}$ to $< 10^{-12}$ while hydrostatic pressure $P_\mathrm{atm}$ throttles subsequent venting.
When `atmosphere.active = false` and `escape.multi_species = true`, each species in `escape.species_list` integrates independently through this law.

**Where this is checked.** `test/test_jeans_escape.jl` and [Jeans Escape](../reference/benchmarks/jeans_escape.md).

### Stellar XUV Energy-Limited Escape and Tidal Roche Factor

Intense young-star extreme-ultraviolet irradiation drives bulk photoevaporative outflow when `escape.xuv_driven = true` (default `false`).
At orbital distance $d_\mathrm{AU}$, flux follows $F_\mathrm{XUV} = F_\mathrm{sat}/d_\mathrm{AU}^2$ for $t \le t_\mathrm{sat}$ (`F_xuv_1au_sat = 1.361 W/m^2`, `t_sat_yr = 1.0e8 yr`) and decays as $(t/t_\mathrm{sat})^{-\beta_\mathrm{XUV}}$ (`beta_xuv = 1.23`) thereafter ([Ribas et al., 2005](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).
With `escape.tidal_correction = true` (default) and Hill-to-body ratio $\xi = R_H / R_\mathrm{planet} > 1$, `compute_roche_lobe_correction` and `compute_energy_limited_escape_flux` ([Watson et al., 1981](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Erkaev et al., 2007](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)) evaluate:

$$K_\mathrm{tide} = \mathrm{clamp}\!\left(1 - \frac{3}{2\xi} + \frac{1}{2\xi^3},\,10^{-4},\,1\right), \qquad \dot{M}_\mathrm{XUV} = \frac{\epsilon_\mathrm{XUV}\pi R_\mathrm{XUV}^2 F_\mathrm{XUV} R_\mathrm{planet}}{G M_\mathrm{planet} K_\mathrm{tide}}$$

Default efficiency is `escape.epsilon_xuv = 0.15` at $R_\mathrm{XUV} = \texttt{r\_xuv\_ratio}\cdot R_\mathrm{planet}$ (`r_xuv_ratio = 1.0`), setting mass flux $\phi_\mathrm{XUV} = \dot{M}_\mathrm{XUV}/(4\pi R_\mathrm{exo}^2)$.

**Where this is checked.** `test/test_xuv_escape.jl` and `test/test_jeans_escape.jl`.

### Multi-Species Collisional Drag and Active-Set Escape Closure

When `atmosphere.active = true` and `atmosphere.crossover_active = true` after disk dispersal with at least two gas species present, escaping light gases drag heavier molecules upward by 1-D Burgers-Stefan-Maxwell collisions ([Burgers, 1969](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).
At total driving mass flux $\phi_\mathrm{base} = \max(\phi_\mathrm{thermal}, \phi_\mathrm{XUV})$, `solve_multispecies_escape_closure` implements the $N$-species convex active-set closure of [Attia and Lichtenberg (2026)](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium) over non-negative drift indicators $w_j = \Phi_j / X_j \ge 0$ (number flux $\Phi_j$, mole fraction $X_j$):

$$\min_{\mathbf{w} \ge 0}\;\frac{1}{4}\sum_{j=1}^N\sum_{k=1}^N \frac{X_j X_k}{b_{jk}}(w_j - w_k)^2 + \sum_{j=1}^N \frac{m_j g}{k_B T_\mathrm{exo}} X_j w_j \quad \text{subject to} \quad \sum_{j=1}^N m_j X_j w_j = \phi_\mathrm{base}$$

Each escaping candidate set $\mathcal{A}$ ($w_j > 0$, retained complement $\mathcal{R}$ with $w_k = 0$) solves the linear Karush-Kuhn-Tucker (KKT) system for $(\mathbf{w}_{\mathcal{A}}, C)$ and checks $R_k = \sum_{i\in\mathcal{A}} X_i w_i / b_{ik} - (m_k g/[k_B T_\mathrm{exo}] - C) \le 0$ for all $k \in \mathcal{R}$.
Binary diffusion parameters $b_{ij}(T) = b_{ij}(1000\;\text{K})(T/1000)^{0.75}$ combine 91 atomic pairs ([Attia and Lichtenberg, 2026](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)), molecular tables ([Marrero and Mason, 1972](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Zahnle and Kasting, 2023](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)), and reduced-mass hard-sphere scaling anchored to $\mathrm{H_2\text{-}CO_2}$ ($b_\mathrm{anchor} = 4.09\times 10^{21}\;\text{m}^{-1}\text{s}^{-1}$, $d_{\mathrm{H_2}} = 289\;\text{pm}$, $d_{\mathrm{CO_2}} = 330\;\text{pm}$).
The KKT solution recovers binary crossover mass $m_c = m_\mathrm{H} + k_B T_\mathrm{exo}\Phi_\mathrm{H}/(b_{j,\mathrm{H}} g X_\mathrm{H})$ ([Zahnle and Kasting, 1986](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Hunten et al., 1987](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)), equal-drag binary partition ([Chassefière, 1996](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)), and ternary limits ([Zahnle et al., 1990](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Gu and Chen, 2023](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)), while `compute_escape_fractionation_factors` returns $\alpha_{ij} = w_i / w_j$.

**Where this is checked.** `test/test_atmosphere.jl`, [Coupled Atmosphere](../reference/benchmarks/coupled_atmosphere.md), and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Zero-dimensional-solubility,-graphite-saturation,-and-crossover-escape).
