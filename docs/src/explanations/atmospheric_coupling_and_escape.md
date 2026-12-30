# Atmospheres, Degassing & Escape

Once internal heating melts outer silicate shells or vents pore fluids onto a growing body, outgassed volatiles interact with nebular gas, thermal infrared radiation, and escape to space.
Small planetesimals up to about 100 km in radius have weak surface gravity: at 200 K on a 100 km rocky body, thermal energy exceeds gravitational binding energy for water vapor, so vented gas escapes rapidly by hydrodynamic blow-off.
Larger planetary embryos bind transient disk gas envelopes, trap outgoing interior heat behind infrared greenhouse blankets, and fractionate escaping gas mixtures by collisional drag.

This chapter covers three coupled atmospheric processes:
- Magma-ocean volatile degassing and melt-atmosphere equilibrium.
- Coupled C-H-N-O-S reservoir tracking, nebular gas capture and boil-off, and radiative blanketing.
- Thermal Jeans effusion, sound-speed blow-off, photoevaporation by X-rays and extreme ultraviolet radiation (XUV), and multi-species drag escape.

Melt solubility laws and cold-lid venting appear in [Volatile Solubility & Cold Venting](degassing_and_venting.md).
Configuration parameters and defaults appear in [Configuration Schema](../reference/config_schema.md#atmosphere).

---

## Magma-Ocean Degassing and Melt-Atmosphere Equilibrium

### Convective Zone Selection and Dynamic-Flux Extraction

Magma-ocean degassing extracts dissolved volatiles only from shallow, well-molten silicate parcels that participate in vigorous near-surface convection.
By default, a rock parcel qualifies for open magma-ocean degassing when it lies inside the outer 10 % of the body's radius and its silicate melt fraction reaches at least 40 %, above the crystal-mush lockup transition.

In the dynamic-flux mode, any volatile concentration exceeding melt saturation at the current surface pressure exsolves over the time step while respecting any solid mineral retention floor in residual crystals.
If no coupled 1-D atmosphere is active while atmospheric escape is enabled, the extracted gas routes directly to the escape integrator so lost gas accumulates in the escaped reservoir and any gravitationally bound gas builds surface back-pressure.

!!! details "Melt-weighted temperature, extraction formula, and configuration"
    In `src/physics/magma_ocean_degassing.jl` (`magma_degassing.active = false` by default; [Configuration Schema](../reference/config_schema.md#magma_degassing)), rock markers (`tm < 3`) degas when $r_m \ge f_\mathrm{degas} R_\mathrm{planet}$ (`degas_depth_fraction = 0.90`) and $F_m \ge F_\mathrm{thresh}$ (`F_melt_threshold = 0.40`, $F_m > 0$) at melt-mass-weighted mean temperature $T_\mathrm{melt,mean} = (\sum_m T_m m_{\mathrm{melt},m})/(\sum_m m_{\mathrm{melt},m})$ ($1500.0\;\text{K}$ fallback).
    Under `magma_degassing.mode = :dynamic_flux` (`water_As = 0.40`, `nitrogen_law = :libourel2003`, `efficiency` $= \epsilon_\mathrm{eff} = 1.0$), `degas_magma_ocean_markers!` extracts mass fraction $ex = \min(\max(0, w - w_\mathrm{ret}), \max(0, w/F_m - w_\mathrm{sat})F_m\epsilon_\mathrm{eff})$.
    Both modes take the water coefficient (`water_As`) and the nitrogen law from `[magma_degassing]`, and the laws `water_law`, `co_law`, `ch4_law`, `co2_law` and `sulfide_law`, the 2 nitrogen coefficients and `graphite_saturation` from `[volatiles]`.
    They always count carbon and sulfur: `volatiles.carbon_active` and `volatiles.sulfur_active` have no effect on a simulation, in which melt of the interior releases only water.
    With `magma_degassing.redox_coupled = false` both modes degas at the IW buffer.
    In `:dynamic_flux`, `graphite_saturation` limits the carbon of the surface gas and turns surplus carbon of the released gas into graphite; the carbon that the melt can dissolve has no graphite limit in this mode.

**Where this is checked.** `test/test_magma_degassing.jl` and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Differentiating-planetesimal-core-partitioning-and-magma-ocean-outgassing).

### Coupled Melt-Atmosphere Equilibrium Partitioning

When full equilibrium coupling between a magma ocean and an overlying 1-D atmosphere is enabled, the melt and gas reservoirs solve for simultaneous H, C, N, and S mass balance at the mean magma temperature and local oxygen fugacity (the effective partial pressure of $\mathrm{O_2}$ measuring melt oxidation state; [Redox, Partitioning & Mineralogy](redox_partitioning_mineralogy.md)).
Four primary gas partial pressures ($\mathrm{H_2O}$, $\mathrm{CO_2}$, $\mathrm{N_2}$, and $\mathrm{SO_2}$) determine six reduced and intermediate companion gases ($\mathrm{H_2}$, $\mathrm{CO}$, $\mathrm{CH_4}$, $\mathrm{NH_3}$, $\mathrm{H_2S}$, and $\mathrm{S_2}$), setting total surface pressure by Dalton's law and dissolved melt volatile masses by their solubility laws.

Whenever carbon partial pressures reach the graphite saturation ceiling ([French, 1966](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation); [Holloway et al., 1992](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)), surplus carbon precipitates onto molten markers as solid graphite.
Because dissolved volatile concentrations write back onto markers after convergence, the coupled solver captures both magma outgassing during decompression and atmospheric ingassing when nebular or outgassed surface pressures rise.

!!! details "Four-carrier Newton-Armijo solver and Picard fallback"
    With `magma_degassing.mode = :equilibrium` and `atmosphere.active = true`, `solve_magma_ocean_volatile_partitioning` iterates on $u = [\ln p_{\mathrm{H_2O}}, \ln p_{\mathrm{CO_2}}, \ln p_{\mathrm{N_2}}, \ln p_{\mathrm{SO_2}}]$ with $P_\mathrm{surf} = \sum_{i=1}^{10} p_i$, $M_{\mathrm{atm},i} = (4\pi R_\mathrm{planet}^2/g) p_i (\mu_i/\bar{\mu})$, $\bar{\mu} = \sum_i p_i \mu_i / P_\mathrm{surf}$, and graphite surplus $M_\mathrm{graphite} = \max(0, M_\mathrm{tot,C} - M_\mathrm{melt,C} - M_\mathrm{atm,C})$ stored on `markers.groups.redox.nC_graphite_m` (or `markers.groups.volatiles.X_graphite_m`), writing back $X_i[m] = X_i^\mathrm{melt} F_m[m]$.
    Forward-difference Newton-Raphson steps ($\|\Delta u\|_\infty \le 4.0$, up to 30 Armijo halvings) converge $|M_{\mathrm{calc},E} - M_{\mathrm{tot},E}|/(\mathrm{rtol}\,M_{\mathrm{tot},E} + \mathrm{atol}_E) \le 1$ (`rtol = 1e-10`, `atol_E = 1e-12 sum M_tot`), with a 500-step Picard fallback before `ConvergenceError`.

**Where this is checked.** `test/test_magma_degassing.jl` and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Differentiating-planetesimal-core-partitioning-and-magma-ocean-outgassing).

---

## Closed-System Speciation and Nebular Gas Envelopes

### Elemental Conservation and Closed-System Gas Speciation

As an outgassed atmosphere cools or loses light hydrogen to space, molecular ratios shift continuously even when no new gas vents from the interior.
To prevent numerical drift across chemical re-speciation steps, the 1-D atmosphere tracks five conserved elemental mass reservoirs (H, C, N, S, and stoichiometric gas O) alongside ten molecular gas species, condensed graphite, and cumulative escaped mass.

At each step, a bracketed bisection solver finds the unique internal oxygen fugacity at which the oxygen bound inside $\mathrm{H_2O}$, $\mathrm{CO}$, $\mathrm{CO_2}$, and $\mathrm{SO_2}$ matches the conserved gas oxygen inventory.
During coupled time-stepping runs, any surplus gas oxygen left behind after preferential hydrogen escape is booked into the atmospheric oxygen-buffer accumulator instead of stalling atmospheric convergence.

!!! details "`AtmosphereState` inventories, graphite constant offset, and excess-oxygen handling"
    In `src/atmosphere.jl` (`atmosphere.active = false` by default), `AtmosphereState` stores `ElementInventory`, `SpeciesInventory`, `escaped`, and `m_graphite` (excluded from $P_\mathrm{surf}$).
    Surface venting feeds `AtmosphereState` stoichiometrically (`volatiles.speciation_active = false`, mapping $\mathrm{H_2O, C, N, S}$ to $\mathrm{H_2O, CO_2, N_2, H_2S}$) or via `speciate_vented_volatiles`.

    Closed-system speciation (`speciate_closed_system`, 120-step bisection on $\log_{10} f_{\mathrm{O}_2}$, elemental closure `rtol = max(1e-6, 10*tol)`) uses graphite ceiling $\log_{10} K_{\mathrm{CO_2}} = 20586/T - 0.039$; `:CCO` ($20590/T - 0.043$) minus closed-system is $4/T - 0.004\;\text{dex}$ ($0\;\text{dex}$ at 1000 K, $-1.33\times 10^{-3}\;\text{dex}$ at 1500 K).
    In `equilibrate_atmospheric_speciation!`, `handle_excess_O = true` adds oxygen exceeding full $\mathrm{H_2O/CO_2/SO_2}$ oxidation to `AtmosphereState.dO_buffer` (positive for net gas-to-rock oxygen transfer, booked on `AtmosphereState` without altering rock marker iron arrays), whereas standalone `handle_excess_O = false` throws `ConvergenceError`.

**Where this is checked.** `test/test_atmosphere.jl`, `test/test_volatile_solubility_hcns.jl`, and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md).

### Nebular Gas Capture and Disk-Dispersal Boil-Off

Massive planetary embryos embedded inside a gas-rich protoplanetary disk gravitationally bind an isothermal $\mathrm{H_2/He}$ envelope inside the smaller of their Bondi and Hill radii.
Three-dimensional disk shear recycles outer streamlines back into the nebula, capping the retained gas mass at a fixed fraction of the capture-sphere volume ([Ormel et al., 2015](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).
When photoevaporation later clears the surrounding disk gas, ambient pressure support vanishes and the over-pressured primordial envelope sheds excess mass by hydrodynamic boil-off over a characteristic $10^4\;\text{yr}$ relaxation timescale.

!!! details "Isothermal Bondi-Hill integral and boil-off relaxation equations"
    With capture radius $R_\mathrm{cap} = \min(R_B, R_H) = \min(GM/c_s^2, a(M/[3M_\star])^{1/3}) > R_\mathrm{planet}$, isothermal density $\rho(r) = \rho_\mathrm{disk}\exp[(GM/c_s^2)(r^{-1} - R_\mathrm{cap}^{-1})]$, and recycling cap `atmosphere.f_rec = 0.10`, equilibrium bound mass and boil-off rate are $M_\mathrm{env}^* = \min(\int_{R_\mathrm{planet}}^{R_\mathrm{cap}} 4\pi r^2\rho(r)\,\mathrm{d}r,\; f_\mathrm{rec}\tfrac{4\pi}{3}R_\mathrm{cap}^3\rho_\mathrm{disk})$ and $\dot{M}_\mathrm{boil} = \max(0, M_\mathrm{env} - M_\mathrm{env}^*)/\tau_\mathrm{boil}$ (`atmosphere.tau_boil = 3.15576e11 s`).

**Where this is checked.** `test/test_atmosphere.jl`.

---

## Semi-Grey Radiative Equilibrium and Thermal Blanketing

How strongly does an outgassed volatile atmosphere slow the conductive cooling of a hot planetesimal or magma ocean?
Infrared-active gases such as water vapor, carbon dioxide, methane, ammonia, and sulfur dioxide build a total thermal infrared optical depth $\tau_\mathrm{IR}$ that reduces the effective surface radiative heat-transfer coefficient $h_\mathrm{rad,eff}$ below its bare-rock value $h_\mathrm{bare}$:

$$\tau_\mathrm{IR} = \frac{1}{4\pi R_\mathrm{planet}^2}\sum_i \kappa_i M_{\mathrm{atm},i}, \qquad h_\mathrm{rad,eff} = \frac{h_\mathrm{bare}}{1 + \frac{3}{4}\tau_\mathrm{IR}}$$

Here $R_\mathrm{planet}$ is the planetary radius in m, $M_{\mathrm{atm},i}$ is the atmospheric mass of species $i$ in kg, and $\kappa_i$ is its specific infrared opacity in $\text{m}^2/\text{kg}$ (strongest for $\mathrm{H_2O}$ at $10^{-2}\;\text{m}^2/\text{kg}$ and weakest for homonuclear $\mathrm{N_2}$ and $\mathrm{H_2}$ at $10^{-5}\;\text{m}^2/\text{kg}$).
An optically thick steam blanket ($\tau_\mathrm{IR} \gg 1$) throttles outgoing radiative heat loss and keeps the surface warm under two-stream radiative equilibrium ([Guillot, 2010](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).

!!! details "Guillot two-stream, Eddington grey, and isothermal surface temperature modes"
    Three `atmosphere.mode` options set equilibrium surface temperature $T_\mathrm{surf,eq} = \max(T_\mathrm{skin,floor}, T_\mathrm{calc})$ (`T_skin_floor = 50.0 K`), feeding `apply_radiative_surface_boundary!` and sticky-air `prepare_step_ambient!` with $T_\mathrm{int} = (F_\mathrm{int}/\sigma_\mathrm{SB})^{1/4}$:
    - `:guillot` (default; [Guillot, 2010](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)): $T^4(\tau_\mathrm{IR}) = \tfrac{3}{4}T_\mathrm{int}^4(\tau_\mathrm{IR} + \tfrac{2}{3}) + \tfrac{3}{4}T_\mathrm{eqm}^4[\tfrac{2}{3} + (\gamma_v\sqrt{3})^{-1} + (\gamma_v/\sqrt{3} - (\gamma_v\sqrt{3})^{-1})e^{-\gamma_v\tau_\mathrm{IR}\sqrt{3}}]$ (`atmosphere.gamma_guillot = 0.10`, `atmosphere.albedo = 0.20` with isotropic $T_\mathrm{eqm}^4 = (1 - A_\mathrm{atm})T_\mathrm{amb}^4$ versus directional $\tfrac{1}{4}(1 - A_\mathrm{atm})T_\mathrm{irr}^4$).
    - `:grey`: $T_\mathrm{calc} = T_\mathrm{amb}(1 + \tfrac{3}{4}\tau_\mathrm{IR})^{1/4}$.
    - `:isothermal`: $T_\mathrm{calc} = T_\mathrm{amb}$.

**Where this is checked.** `test/test_atmosphere.jl`.

---

## Thermal, Photoevaporative, and Multi-Species Escape

### Jeans Effusion and Hydrodynamic Sound-Speed Blow-Off

Thermal gas escape is governed by the dimensionless Jeans parameter $\lambda = GMm/(k_B T_\mathrm{exo} R_\mathrm{exo})$, the ratio of gravitational binding energy to thermal energy for a molecule of mass $m$ at exobase radius $R_\mathrm{exo}$ and temperature $T_\mathrm{exo}$ ([Jeans, 1925](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Chamberlain and Hunten, 1987](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).
Three physical escape regimes emerge across body masses:
- **Gravitationally bound ($\lambda > 100$).** Thermal escape shuts off completely.
- **Kinetic Jeans effusion ($2 \le \lambda \le 100$).** Only fast molecules in the Maxwell-Boltzmann tail escape from the exobase.
- **Transonic hydrodynamic blow-off ($\lambda < 1$).** Gravity cannot confine the warm gas, driving a bulk outflow at the sound speed (smoothly blended across $1 \le \lambda \le 2$).

Because molecules below the exobase collide before escaping, thermal loss drains only up to the collision-limited exobase column mass $M_\mathrm{exo,col}$ at rate $k_\mathrm{escape}$:

$$\frac{\mathrm{d}M_\mathrm{atm}}{\mathrm{d}t} = \dot{M}_\mathrm{vent} - k_\mathrm{escape}\min\!\left(M_\mathrm{atm},\,M_\mathrm{exo,col}\right)$$

Here $M_\mathrm{atm}$ is the bound atmospheric species mass in kg and $\dot{M}_\mathrm{vent}$ is the surface venting supply rate in kg/s.
An exact analytical integrator advances this piecewise-linear equation across both thin and thick atmospheric regimes while feeding the retained hydrostatic surface pressure back into the venting cold trap.

!!! details "Jeans rate, blow-off smoothstep, exobase column cap, and analytical ODE step"
    In `src/physics/escape.jl` (`escape.active = false` by default, `escape.T_exobase = 200.0 K`, `escape.gamma = 1.4`, CODATA Boltzmann constant $k_B = 1.380649\times 10^{-23}\;\text{J/K}$), $v_\mathrm{th} = \sqrt{2 k_B T_\mathrm{exo}/m}$ and $H = k_B T_\mathrm{exo}/(mg)$ give $k_\mathrm{Jeans} = [v_\mathrm{th}/(2\sqrt{\pi}H)](1 + \lambda)e^{-\lambda}$ for $2 \le \lambda \le 100$.
    With `escape.hydrodynamic = true` (default), a $C^1$ cubic smoothstep over $\lambda \in [1, 2]$ transitions to $k_\mathrm{blowoff} = c_s/R_\mathrm{exo}$ ($c_s = \sqrt{\gamma_\mathrm{ad} k_B T_\mathrm{exo}/m}$) for $\lambda < 1$.
    Neutral cross-section $\sigma_\mathrm{coll} = 3.0\times 10^{-19}\;\text{m}^2$ sets $M_\mathrm{exo,col} = 4\pi R_\mathrm{exo}^2 m/\sigma_\mathrm{coll}$ and $P_\mathrm{amb,eff} = P_\mathrm{amb} + M_\mathrm{atm}g/(4\pi R_\mathrm{planet}^2)$.
    The integrator `evolve_atmospheric_species_inventory` closes $\Delta M_\mathrm{escaped}$ to $< 10^{-12}$ (Taylor-expanded for $k_\mathrm{escape}\Delta t < 10^{-6}$); when `atmosphere.active = false` and `escape.multi_species = true`, each species in `escape.species_list` evolves independently.

**Where this is checked.** `test/test_jeans_escape.jl` and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Zero-dimensional-solubility,-graphite-saturation,-and-crossover-escape).

### Stellar XUV Photoevaporation and Multi-Species Collisional Drag

Young stars emit intense XUV radiation that stays saturated for roughly the first 100 Myr before decaying as a power law in stellar age ([Ribas et al., 2005](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).
Absorbed XUV heating in the upper atmosphere drives energy-limited photoevaporative mass loss, enhanced by stellar tidal gravity when the planetary Hill sphere approaches the body radius ([Watson et al., 1981](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Erkaev et al., 2007](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).

After the protoplanetary disk disperses, a vigorous outflow of light hydrogen or water vapor collides with heavier molecules such as $\mathrm{CO_2}$, $\mathrm{N_2}$, and $\mathrm{SO_2}$ and drags them upward ([Burgers, 1969](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Zahnle and Kasting, 1986](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Hunten et al., 1987](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).
Instead of restricting drag to a two-species crossover approximation, the coupled atmosphere solves the collisional drag balance simultaneously for any number of gas species ([Attia and Lichtenberg, 2026](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).
That solution identifies which heavy gases remain gravitationally bound and how strongly escaping species fractionate relative to one another, reproducing classic binary and ternary crossover limits ([Zahnle et al., 1990](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Chassefière, 1996](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Gu and Chen, 2023](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).

Set `atmosphere.active`, `escape.active` and `escape.xuv_driven` to `true` for XUV escape.
Without the coupled atmosphere, `escape.xuv_driven` has no effect.
The coupled model requires gas in the atmosphere and a disk gas density of exactly zero for thermal or XUV escape.
A disabled disk gives zero density from the start.
In the coupled model, an enabled disk with the default `disk.dispersal_active = false` prevents both forms of escape.
With dispersal active, escape must wait until the dispersal weight rounds to 1, well after the midpoint `disk.t_dispersal_myr`.
The model uses the larger of the thermal and XUV escape fluxes.

!!! details "Energy-limited XUV flux, Roche tidal factor, and Karush-Kuhn-Tucker (KKT) drag equations"
    The stellar flux is $F_\mathrm{XUV} = F_\mathrm{sat}/d_\mathrm{AU}^2$ for $t \le t_\mathrm{sat}$, where $d_\mathrm{AU}$ is the orbital distance in astronomical units.
    The defaults are `F_xuv_1au_sat = 1.361 W/m^2` and `t_sat_yr = 1.0e8 yr`.
    After saturation, the flux decreases as $(t/t_\mathrm{sat})^{-1.23}$ (`beta_xuv = 1.23`).
    For Hill ratio $\xi = R_H/R_\mathrm{planet} > 1$, `compute_roche_lobe_correction` and `compute_energy_limited_escape_flux` evaluate $K_\mathrm{tide} = \mathrm{clamp}(1 - \tfrac{3}{2\xi} + \tfrac{1}{2\xi^3}, 10^{-4}, 1)$ and $\dot{M}_\mathrm{XUV} = \epsilon_\mathrm{XUV}\pi R_\mathrm{XUV}^2 F_\mathrm{XUV} R_\mathrm{planet}/(G M_\mathrm{planet} K_\mathrm{tide})$ (`epsilon_xuv = 0.15`, `r_xuv_ratio = 1.0`, $\phi_\mathrm{XUV} = \dot{M}_\mathrm{XUV}/[4\pi R_\mathrm{exo}^2]$).

    When `atmosphere.active = true` and `atmosphere.crossover_active = true` post-dispersal with $N \ge 2$ species at $\phi_\mathrm{base} = \max(\phi_\mathrm{thermal}, \phi_\mathrm{XUV})$, `solve_multispecies_escape_closure` (`src/atmosphere.jl`) minimizes $\tfrac{1}{4}\sum_{j,k} (X_j X_k/b_{jk})(w_j - w_k)^2 + \sum_j [m_j g/(k_B T_\mathrm{exo})] X_j w_j$ over drift speeds $w_j = \Phi_j/X_j \ge 0$ subject to $\sum_j m_j X_j w_j = \phi_\mathrm{base}$, verifying KKT retention $R_k = \sum_{i\in\mathcal{A}} X_i w_i/b_{ik} - (m_k g/[k_B T_\mathrm{exo}] - C) \le 0$ for all retained $k \in \mathcal{R}$.
    Binary diffusion coefficients $b_{ij}(T) = b_{ij}(1000\;\text{K})(T/1000)^{0.75}$ combine 91 atomic pairs ([Attia and Lichtenberg, 2026](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)), molecular tables ([Marrero and Mason, 1972](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Zahnle and Kasting, 2023](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)), and hard-sphere scaling anchored to $\mathrm{H_2\text{-}CO_2}$ ($4.09\times 10^{21}\;\text{m}^{-1}\text{s}^{-1}$, $d_{\mathrm{H_2}} = 289\;\text{pm}$, $d_{\mathrm{CO_2}} = 330\;\text{pm}$), with fractionation ratios $\alpha_{ij} = w_i/w_j$ (`compute_escape_fractionation_factors`).
    In `test/test_atmosphere.jl`, testset "Multispecies Escape: Three-Species Limiting Flux" checks `solve_multispecies_escape_closure` at the first drag threshold of an $\mathrm{H_2}$, $\mathrm{CO_2}$ ($44.0095\;\text{g/mol}$), and $\mathrm{N_2}$ mixture.

**Where this is checked.** `test/test_xuv_escape.jl`, `test/test_atmosphere.jl`, and [Volatile Transport, Partitioning & Escape](../validation/volatile_transport.md#Zero-dimensional-solubility,-graphite-saturation,-and-crossover-escape).
