# Silicate Rock Melting and Magma Ocean Dynamics

In early-accreted bodies larger than roughly 20 to 30 km in radius, intense $^{26}\mathrm{Al}$ heating can warm the interior past the silicate solidus, transforming solid rock first into a partially molten crystal mush and then into a vigorously convecting magma ocean.
Silicate melting progresses linearly between a pressure-dependent solidus and liquidus while buffering temperature through an apparent latent heat capacity.
Matrix shear viscosity weakens exponentially with melt fraction down to a Stokes solver floor, and an effective soft-turbulence thermal conductivity accounts for rapid magma-ocean convection that a kilometer-scale grid cannot resolve directly.

Two-phase buoyant magma percolation, matrix compaction, and subsolidus sill ponding appear in [Magma Ascent & Matrix Compaction](magma_compaction.md).
Configuration parameters appear in [Configuration Schema](../reference/config_schema.md#melting).

---

## Physical Regimes of Planetesimal Melting

Why does a molten planetesimal need a subgrid convective conductivity law alongside the 2-D Stokes-Darcy flow solver?
True magma-ocean viscosities drop to 0.1 to $100\;\text{Pa}\cdot\text{s}$, producing turbulent Rayleigh numbers above $10^{15}$ with decimeter-thick thermal boundary layers ([Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Solomatov, 2015](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
Because a kilometer-scale mesh with a numerical viscosity floor cannot resolve decimeter plumes, omitting subgrid turbulent heat transport would cause unphysical super-liquidus overheating.

As temperatures climb past the silicate solidus (1400 K at zero pressure), rock passes through three mechanical and thermal regimes:
1. **Partially molten crystal mush (0 to 40 % melt).** Interlocking solid grains still support shear stress while interstitial melt softens rock viscosity and percolates upward by porous flow.
2. **Rheological disaggregation (at and above 40 % melt).** The solid grain framework breaks apart into a crystal-in-liquid suspension whose viscosity drops toward pure-liquid values 16 or more orders of magnitude below solid mantle rock ($10^{19}\;\text{Pa}\cdot\text{s}$ reference).
3. **Soft-turbulence magma ocean.** Vigorous subgrid plumes transport interior radiogenic heat outward across thin boundary layers, buffering mantle temperatures during core formation.

**Where this is checked.** [Melting Shell](../validation/melting_shell.md), [Magma Ocean Conductivity](../validation/magma_ocean_conductivity.md), and [3-D Spherical Geometry & Porous Melting Regimes](../validation/sphere_l16_3d.md).

---

## Thermodynamics of Silicate Melting

### Pressure-Dependent Solidus, Liquidus, and Melt Fraction

A common pressure correction shifts the solidus $T_s(P)$ and liquidus $T_l(P)$ by the same amount.
The default melting interval extends from 1400 K to 1800 K and the default pressure correction is zero.
Inside that interval, equilibrium silicate melt fraction $F_m$ ramps linearly from 0 to 1:

$$F_m(T, P) = \mathrm{clamp}\!\left(\frac{T - T_s(P)}{T_l(P) - T_s(P)},\,0,\,1\right)$$

### Apparent Heat Capacity and Boundary-Crossing Lag

Inside the melting window, rock markers augment their sensible volumetric heat capacity by spreading the silicate latent heat of fusion uniformly over the solidus-to-liquidus temperature interval ([Gerya, 2019](../reference/bibliography.md#Primary-References)):

$$\rho c_{p,\mathrm{eff}} = \rho c_p + \frac{\rho_s L_m}{T_l - T_s}$$

Here $\rho_s$ is solid silicate grain density in $\text{kg/m}^3$ and $L_m$ is silicate latent heat of fusion ($4.0\times 10^5\;\text{J/kg}$ by default).
Only the extra heat capacity integrates to the latent heat per unit volume $\rho_s L_m$ between the solidus and liquidus.
The first term also accounts for sensible heat.

!!! details "Clapeyron parameters, marker guards, and known first-order step lag"
    With `melting.active = true`, both melting temperatures shift by $(\mathrm{d}T/\mathrm{d}P)\max(0,P)$ relative to their values at zero pressure.
    The default solidus and liquidus are 1400 K and 1800 K.
    The default slope `dpdt_clapeyron` is 0 K/Pa.
    `compute_melt_fraction` fixes $F_m = 0$ on sticky air (`tm >= 3`) and throws `DomainError` on non-positive or non-finite temperatures; `rhocp_apparent_silicate` adds $\rho_s L_m/(T_l - T_s)$ strictly on $T_s(P) < T < T_l(P)$.

**Known limit.** Because $\rho c_{p,\mathrm{eff}}$ evaluates at step-start marker temperatures without outer iteration on silicate fusion, crossing $T_s$ or $T_l$ introduces a first-order $\mathcal{O}(\Delta t)$ enthalpy lag bounded by `time.DTmax` ([Nonlinear Iterations & Timesteps](nonlinear_iterations.md#Thermal-Subcycles-and-Apparent-Heat-Capacity-Lag)).

**Where this is checked.** `test/test_melting.jl` and [Melting Shell](../validation/melting_shell.md).

---

## Magma Suspension Rheology

Above the disaggregation threshold, the logarithm of viscosity varies linearly with melt fraction toward the pure liquid value.
Below the threshold, Erebus uses an exponential fit with a model parameter for the slope.

$$\eta(F_m) = \eta_\mathrm{solid}\exp(-\alpha_\eta F_m) \quad \text{for } F_m < \phi_\mathrm{crit}$$

Here $\eta_\mathrm{solid}$ is unmolten rock shear viscosity ($10^{19}\;\text{Pa}\cdot\text{s}$ reference), $\alpha_\eta = 28$ is the melt-weakening slope, and $\phi_\mathrm{crit} = 0.40$ is the crystal disaggregation threshold.
Melt never makes rock stiffer than $\eta_\mathrm{solid}$.
With `melting.active = false` rock does not melt, so it keeps $\eta_\mathrm{solid}$ at every temperature.
Such a run writes one warning when rock passes the solidus, because the rock then takes up no heat of melting.
To keep the monolithic Stokes-Darcy linear system well-conditioned against $10^{19}\;\text{Pa}\cdot\text{s}$ cold crust, the mechanical solver clamps marker viscosity at a numerical floor of $10^{12}\;\text{Pa}\cdot\text{s}$ (whereas iron droplet settling in [Iron Core Formation and Metal Segregation](core_formation.md) uses the Roscoe crystal-suspension curve with its own $0.01\;\text{Pa}\cdot\text{s}$ floor and $10^{23}\;\text{Pa}\cdot\text{s}$ ceiling, bypassing the $10^{12}\;\text{Pa}\cdot\text{s}$ mechanical floor).

!!! details "Disaggregated branch equation and lowest viscosity"
    At the threshold $\phi_\mathrm{crit} = 0.40$, the fit with $\alpha_\eta = 28$ gives a factor $e^{-11.2} \approx 1.37\times 10^{-5}$ before the solver applies its bounds.
    For $F_m \ge \phi_{\mathrm{crit}}$, $\log_{10}\eta(F_m) = \log_{10}\eta(\phi_{\mathrm{crit}}) - [(F_m - \phi_{\mathrm{crit}})/(1 - \phi_{\mathrm{crit}})][\log_{10}\eta(\phi_{\mathrm{crit}}) - \log_{10}\eta_{\mathrm{melt}}]$ (`melting.eta_melt = 10.0 Pa s`), and the mechanical solver uses $\eta_{\mathrm{num}} = \max(\eta_{\min}, \min(\eta_\mathrm{solid}, \eta(F_m)))$ (`solver.etamin = 1e12 Pa s`).
    A rock marker then gets the largest of $\eta_{\mathrm{num}}$ and the viscosity of its pore fluid or ice (`rock_marker_viscosity`).
    The upper limit `solver.etamax = 1e23 Pa s` does not apply to markers.
    It limits grid nodes that yield and the magma through which iron droplets settle.

**Where this is checked.** `test/test_melting.jl` and [Cross-Code Verification (i2elvis_planet)](../validation/i2elvis_crosscode.md).

---

## Subgrid Soft-Turbulence Magma-Ocean Conductivity

### Boundary-Layer Scaling of Turbulent Heat Flux

In soft-turbulence Rayleigh-Benard convection, convective heat flux scales inversely with the cube root of fluid viscosity ($F_\mathrm{conv} \propto \mathrm{Ra}^{1/3} \propto \eta^{-1/3}$; [Kraichnan, 1962](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Solomatov and Stevenson, 1993](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Siggia, 1994](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
To restore the convective heat transport suppressed by the mechanical viscosity floor $\eta_\mathrm{num}$, molten rock markers scale their baseline conductive thermal conductivity $k_\mathrm{cond}$ by the viscosity ratio $(\eta_\mathrm{num}/\eta_\mathrm{fluid})^\beta$:

$$k_\mathrm{turb} = \max\!\left(k_\mathrm{cond},\;\mathrm{clamp}\!\left(k_\mathrm{cond}\left(\frac{\eta_\mathrm{num}}{\eta_\mathrm{fluid}}\right)^\beta,\,k_\mathrm{floor},\,k_\mathrm{cutoff}\right)\right)$$

Here $\eta_\mathrm{fluid}$ is the reference convecting silicate liquid viscosity ($100\;\text{Pa}\cdot\text{s}$ by default, configured separately from the $10\;\text{Pa}\cdot\text{s}$ interstitial percolation viscosity in [Magma Ascent & Matrix Compaction](magma_compaction.md)) and $\beta = 1/3$ is the soft-turbulence boundary-layer exponent (or $\beta = 1/2$ to match the square-root viscosity law of the `i2elvis` code; [Gerya, 2019](../reference/bibliography.md#Primary-References)).

### Smooth Onset and Surface-Contrast Regularization

Switching conductivity abruptly by three orders of magnitude at 40 % melt would create sharp numerical heat-flux spikes between neighboring grid cells.
Four smooth regularizations keep magma-ocean thermal transport well-behaved:
1. **Smooth melt-fraction ramp** introduces turbulent enhancement with zero initial slope over the 30 % to 50 % melt band.
2. **Mush viscosity matching** blends the reference liquid viscosity smoothly over that same band so enhanced conductivity never dips below bare rock conduction.
3. **Near-surface contrast damping** turns off subgrid turbulent enhancement smoothly as parcel temperatures approach the cold 300 K surface reference.
4. **Logarithmic conductivity blending** mixes bare-rock and turbulent conductivity in log space on each marker before arithmetic averaging onto thermal grid faces.

!!! details "Regularization weights and time-step projection sequence"
    In `regularized_soft_turbulence_conductivity` (`melting.soft_turbulence = true`, `eta_fluid_silicate = 100.0 Pa s`, `turb_exponent = 1/3`, `[k_turb_floor, k_turb_cutoff] = [1e-3, 1e6] W/(m K)`), $\xi_F = \mathrm{clamp}((F_m - 0.30)/(0.50 - 0.30), 0, 1)$ defines Hermite weight $w_F = 3\xi_F^2 - 2\xi_F^3$ (`F_turb_start = 0.30`, `F_turb_end = 0.50`), $\ln\eta_\mathrm{fluid}(F_m) = (1 - \xi_F)\ln\eta_\mathrm{num}(F_m) + \xi_F\ln\eta_\mathrm{fluid,silicate}$, and quadratic surface weight $w_{T,\mathrm{melt}} = \mathrm{clamp}(\max(0, T - 300.0)/10.0, 0, 1)^2$ (`T_surface_ref = 300.0 K`, `dT_turb_min = 10.0 K`).
    With $w_\mathrm{total} = w_F w_{T,\mathrm{melt}}$, $\log_{10}\tilde{k} = (1 - w_\mathrm{total})\log_{10} k_\mathrm{cond} + w_\mathrm{total}\log_{10} k_\mathrm{turb}$ sets marker `ktotalm`, which projects arithmetically onto `KX` and `KY` faces (retaining uncut rock-only `KXu`/`KYu` faces in `:fixed` surface mode) for `solve_thermal_energy!`.

The 4 example files `configs/magma_ocean_cooling_turb_*.toml` use an [insulated box](boundary_conditions_and_limits.md#Heat-loss-and-the-insulated-box), so their rock cools only to the mean temperature of the rock and the air.

**Where this is checked.** `test/test_soft_turbulence.jl` and [Magma Ocean Conductivity](../validation/magma_ocean_conductivity.md).
