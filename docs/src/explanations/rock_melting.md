# Silicate Rock Melting and Magma Ocean Dynamics

In early-accreted bodies larger than about $20$ to $30\;\text{km}$, intense $^{26}\mathrm{Al}$ heating can drive rock from a solid framework through a partially molten crystal mush into a convecting magma ocean.
`Erebus.jl` models silicate melting linearly between a pressure-dependent solidus and liquidus and buffers fusion enthalpy through an apparent heat capacity.
Matrix viscosity weakens exponentially up to a disaggregation threshold $\phi_\mathrm{crit}$ above a Stokes solver floor, while an effective soft-turbulence conductivity represents unresolved magma-ocean heat transport.

Two-phase buoyant silicate melt percolation, matrix compaction, and subsolidus sill ponding appear in [Magma Ascent & Matrix Compaction](magma_compaction.md).

---

## Physical Regimes of Planetesimal Melting

Why does a molten planetesimal require a subgrid convective conductivity closure alongside the Stokes-Darcy flow solver?
Kilometre-scale staggered grids with a numerical viscosity floor cannot resolve decimetre thermal boundary layers directly, so omitting subgrid convection causes unphysical super-liquidus overheating.
In bodies above about $20$ to $30\;\text{km}$ accreting in the first $\sim 1.5\;\text{Myr}$ after Calcium-Aluminium-rich Inclusions (CAIs), $^{26}\mathrm{Al}$ and $^{60}\mathrm{Fe}$ heating pushes temperatures past the silicate solidus ($\approx 1400\;\text{K}$) and disaggregation threshold ($\phi_\mathrm{crit} = 0.40$), dropping magma viscosity to $10^{-1}$ to $10^2\;\text{Pa}\cdot\text{s}$ (at melt density $\rho_\mathrm{melt} = 2800\;\text{kg/m}^3$).

Melting planetesimals pass through three coupled mechanical and thermal regimes:
1. **Partially molten crystal mush ($0 < F_m < \phi_\mathrm{crit}$).** Solid silicate grains stay in load-supporting contact while interstitial melt softens matrix viscosity and migrates via porous Darcy percolation ([Magma Ascent & Matrix Compaction](magma_compaction.md)).
2. **Rheological disaggregation ($F_m \ge \phi_\mathrm{crit}$).** Crystal frameworks break apart into a liquid suspension whose true physical viscosity drops by 16 to 22 orders of magnitude below solid mantle rock ($10^{18}$ to $10^{21}\;\text{Pa}\cdot\text{s}$).
3. **Soft-turbulence magma-ocean convection.** Rayleigh numbers reach $10^{15}$ to $10^{20}$ (thermal boundary thickness $\delta \sim R\,\mathrm{Ra}^{-1/3} \sim 0.2\;\text{m}$ at $R = 50\;\text{km}$), rapidly venting interior heat and buffering temperatures during core formation ([Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Solomatov, 2015](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).

**Where this is checked.** [Melting Shell](../validation/melting_shell.md), [Magma Ocean Conductivity](../validation/magma_ocean_conductivity.md), and [3-D Spherical Geometry & Porous Melting Regimes](../validation/sphere_l16_3d.md).

---

## Thermodynamics of Silicate Melting

### Pressure-Dependent Solidus, Liquidus, and Melt Fraction

Parallel linear Clapeyron slopes shift the silicate solidus and liquidus upward with marker pressure at constant melting-interval width (`melting.active = true`), and linear temperature interpolation clamps equilibrium melt fraction $F_m$ to $[0, 1]$.

From zero-pressure solidus $T_{s,0}$ (`melting.T_solidus`, default $1400.0\;\text{K}$), liquidus $T_{l,0}$ (`melting.T_liquidus`, default $1800.0\;\text{K}$), and Clapeyron slope $\mathrm{d}T/\mathrm{d}P$ (`melting.dpdt_clapeyron`, default $0.0\;\text{K/Pa}$, typical $1.2\times 10^{-7}\;\text{K/Pa}$ or $120\;\text{K/GPa}$), local phase boundaries at pressure $P$ in $\text{Pa}$ are:

$$T_s(P) = T_{s,0} + \frac{\mathrm{d}T}{\mathrm{d}P}P, \qquad T_l(P) = T_{l,0} + \frac{\mathrm{d}T}{\mathrm{d}P}P$$

Because both curves share $\mathrm{d}T/\mathrm{d}P$, the melting interval $\Delta T_\mathrm{melt} = T_l(P) - T_s(P) = 400.0\;\text{K}$ remains invariant with depth.
For rock markers (`tm < 3`; sticky-air markers with `tm >= 3` fix $F_m = 0$, and non-positive or non-finite temperatures throw `DomainError`), `compute_melt_fraction` evaluates:

$$F_m(T, P) = \mathrm{clamp}\!\left(\frac{T - T_s(P)}{T_l(P) - T_s(P)},\,0.0,\,1.0\right)$$

**Where this is checked.** `test/test_melting.jl` verifies Clapeyron shifts, $[0, 1]$ bounds, and `DomainError` input guards.

### Apparent Heat Capacity and Boundary-Crossing Lag

Inside the solidus-liquidus interval, `rhocp_apparent_silicate` augments rock-marker volumetric heat capacity by $\rho_s L_m / (T_l - T_s)$, which integrates to the exact silicate fusion enthalpy $\rho_s L_m$ in the small-step limit (Section 16.6 of [Gerya, 2019](../reference/bibliography.md#Primary-References)).

With solid grain density $\rho_s$ in $\text{kg/m}^3$ and silicate latent heat $L_m$ (`melting.L_melt`, default $4.0\times 10^5\;\text{J/kg}$), effective volumetric heat capacity in $\text{J/(m}^3\cdot\text{K)}$ is:

$$\rho c_{p,\mathrm{eff}} = \rho c_p + \rho_s L_m \frac{\partial F_m}{\partial T}, \qquad \frac{\partial F_m}{\partial T} = \begin{cases} 1/(T_l - T_s), & T_s(P) < T < T_l(P) \\ 0, & \text{otherwise} \end{cases}$$

Integrating $(\rho c_{p,\mathrm{eff}} - \rho c_p)$ from $T_s$ to $T_l$ recovers $\rho_s L_m$ identically.
**Known limit.** Because `Erebus.jl` evaluates $\rho c_{p,\mathrm{eff}}$ at step-start marker temperatures without outer enthalpy iteration on silicate melting, a marker entering or leaving $(T_s, T_l)$ during a step registers the jump one step late, introducing a first-order $\mathcal{O}(\Delta t)$ enthalpy error of at most the latent heat of one step, bounded via `time.DTmax` ([Nonlinear Iterations & Timesteps](nonlinear_iterations.md#Thermal-Subcycles-and-Apparent-Heat-Capacity-Lag)).

**Where this is checked.** [Melting Shell](../validation/melting_shell.md) measures the full-loop latent-heat plateau and $\mathcal{O}(\Delta t)$ convergence against a 1-D spherical enthalpy reference.

---

## Magma Suspension Rheology

Matrix shear viscosity decays exponentially with melt fraction $F_m$ below the rheological disaggregation threshold $\phi_\mathrm{crit} = 0.40$, transitions log-linearly toward liquid magma viscosity above $\phi_\mathrm{crit}$, and clamps at `solver.etamin` so the Stokes-Darcy matrix stays well-conditioned ([Costa et al., 2009](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Gerya, 2019](../reference/bibliography.md#Primary-References)).

Two physical branches join continuously ($C^0$) at $F_m = \phi_\mathrm{crit}$ (`melting.phi_crit`, default $0.40$), followed by a Stokes solver clamp:
1. **Partially molten framework ($F_m < \phi_\mathrm{crit}$).** Exponential melt weakening from unmolten viscosity $\eta_\mathrm{solid}$ (`etasolidm` below `thermodynamics.tmsolidphase`, `etasolidmm` above) with exponent $\alpha_\eta = 28.0$ (`melting.alpha_eta`), reducing viscosity by $\exp(-11.2) \approx 1.37\times 10^{-5}$ at $F_m = 0.40$:

$$\eta(F_m) = \eta_\mathrm{solid}\exp(-\alpha_\eta F_m)$$

2. **Disaggregated crystal suspension ($F_m \ge \phi_\mathrm{crit}$).** Log-linear transition down to pure silicate melt viscosity $\eta_\mathrm{melt}$ (`melting.eta_melt`, default $10.0\;\text{Pa}\cdot\text{s}$):

$$\log_{10}\eta(F_m) = \log_{10}\eta(\phi_\mathrm{crit}) - \frac{F_m - \phi_\mathrm{crit}}{1 - \phi_\mathrm{crit}}\left[\log_{10}\eta(\phi_\mathrm{crit}) - \log_{10}\eta_\mathrm{melt}\right]$$

Mechanical marker viscosity then clamps to $\eta_\mathrm{num} = \mathrm{clamp}(\eta(F_m), \eta_\min, \eta_\max)$ between `solver.etamin` ($10^{12}\;\text{Pa}\cdot\text{s}$) and `solver.etamax` ($10^{23}\;\text{Pa}\cdot\text{s}$); metal droplet settling in [Iron Core Formation & Metal Segregation](core_formation.md) instead uses the Roscoe crystal-suspension curve with its own suspension viscosity floor and `solver.etamax` ceiling.

**Where this is checked.** `test/test_melting.jl` and [Cross-Code Verification (i2elvis_planet)](../validation/i2elvis_crosscode.md).

---

## Sub-Grid Soft-Turbulence Magma-Ocean Conductivity

### Boundary-Layer Scaling of Turbulent Heat Flux

The mechanical viscosity floor $\eta_\min = 10^{12}\;\text{Pa}\cdot\text{s}$ suppresses convective heat transport that the kilometre-scale grid cannot resolve directly.
With `melting.soft_turbulence = true`, each molten rock marker scales its thermal conductivity by the power-law viscosity ratio $(\eta_\mathrm{num}/\eta_\mathrm{fluid})^\beta$ from soft-turbulence Rayleigh boundary-layer scaling ([Kraichnan, 1962](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Solomatov and Stevenson, 1993](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Siggia, 1994](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).

In soft-turbulence convection, heat flux scales as $F_\mathrm{conv} \propto \mathrm{Ra}^{1/3} \propto \eta^{-1/3}$.
Compensating the ratio between solver-clamped marker viscosity $\eta_\mathrm{num} \ge 10^{12}\;\text{Pa}\cdot\text{s}$ and mush-blended silicate liquid viscosity $\eta_\mathrm{fluid}$ (`melting.eta_fluid_silicate`, default $100.0\;\text{Pa}\cdot\text{s}$ above $F_\mathrm{end}$) defines raw turbulent conductivity $k_\mathrm{turb}$ in $\text{W/(m}\cdot\text{K)}$:

$$k_\mathrm{turb} = \max\!\left(k_\mathrm{cond},\;\mathrm{clamp}\!\left(k_\mathrm{cond}\left(\frac{\eta_\mathrm{num}}{\eta_\mathrm{fluid}}\right)^\beta,\,k_\mathrm{floor},\,k_\mathrm{cutoff}\right)\right)$$

Here $k_\mathrm{cond}$ is baseline porous rock thermal conductivity (`k_porous` under `:henke2012` or fluid-rock `ktotal`, $3.0\;\text{W/(m}\cdot\text{K)}$ at zero porosity), $\beta$ is `melting.turb_exponent` (default $1/3 \approx 0.3333$; set $\beta = 1/2$ for the `i2elvis` square-root viscosity law in Section 16.6.2 of [Gerya, 2019](../reference/bibliography.md#Primary-References)), and $[k_\mathrm{floor}, k_\mathrm{cutoff}] = [10^{-3}, 10^6]\;\text{W/(m}\cdot\text{K)}$ (`melting.k_turb_floor`, `melting.k_turb_cutoff`).

**Where this is checked.** `test/test_soft_turbulence.jl` and [Magma Ocean Conductivity](../validation/magma_ocean_conductivity.md).

### Smoothstep, Viscosity-Matching, and Surface-Contrast Regularization

An abrupt three-order-of-magnitude conductivity step at $F_m = 0.40$ creates sharp flux spikes in $\nabla\cdot(k\nabla T)$.
Unblended $\eta_\mathrm{num}$ softening can also dip below $\eta_\mathrm{fluid}$, and hot melt markers at a cold surface can drain heat too fast.
`regularized_soft_turbulence_conductivity` prevents all three artifacts through Hermite log-blending, mush viscosity matching, and a quadratic surface-temperature ramp (returning $k_\mathrm{cond}$ whenever total weight $w_\mathrm{total} = 0$).

Four coupled regularizations define marker effective conductivity $k_\mathrm{eff}$:
1. **Hermite smoothstep over $[F_\mathrm{start}, F_\mathrm{end}]$ (`melting.F_turb_start = 0.30`, `F_turb_end = 0.50`).** With $\xi_F = \mathrm{clamp}((F_m - F_\mathrm{start})/(F_\mathrm{end} - F_\mathrm{start}), 0, 1)$, weight $w_F(\xi_F) = 3\xi_F^2 - 2\xi_F^3$ gives $C^1$ onset at $F_m = 0.30$ and monotone $C^0$ continuity through slope changes at $\phi_\mathrm{crit} = 0.40$, the $\eta_\min$ clamp ($\approx 0.498$), and $F_\mathrm{end} = 0.50$.
   On the validation pages, rock with peak $F_m > F_\mathrm{start}$ is termed the soft-turbulence mush zone (distinct from the $0 < F_m < \phi_\mathrm{crit}$ crystal mush above).
2. **Mush viscosity matching.** $\ln\eta_\mathrm{fluid}(F_m) = (1 - \xi_F)\ln\eta_\mathrm{num}(F_m) + \xi_F\ln\eta_\mathrm{fluid,silicate}$, guaranteeing $\eta_\mathrm{num}/\eta_\mathrm{fluid} \ge 1$ everywhere so $k_\mathrm{turb} \ge k_\mathrm{cond}$.
3. **Quadratic surface thermal contrast ($w_{T,\mathrm{melt}}$).** Relative to `melting.T_surface_ref` ($300.0\;\text{K}$, distinct from `hydrothermal.T_surface_ref = 273.15 K`) over `melting.dT_turb_min` ($\Delta T_{\min,\mathrm{melt}} = 10.0\;\text{K}$), $w_{T,\mathrm{melt}} = \mathrm{clamp}(\max(0, T - T_{\mathrm{surface,ref}})/\Delta T_{\min,\mathrm{melt}}, 0, 1)^2$ vanishes with zero slope at $T_{\mathrm{surface,ref}}$.
4. **Logarithmic geometric blend.** With total weight $w_\mathrm{total} = w_F(\xi_F)\,w_{T,\mathrm{melt}}$, marker conductivity `ktotalm` is:

$$\log_{10}\tilde{k} = (1 - w_\mathrm{total})\log_{10} k_\mathrm{cond} + w_\mathrm{total}\log_{10} k_\mathrm{turb}, \qquad k_\mathrm{eff} = \max\!\left(k_\mathrm{cond},\;\mathrm{clamp}\!\left(10^{\log_{10}\tilde{k}},\,k_\mathrm{floor},\,k_\mathrm{cutoff}\right)\right)$$

!!! details "How the melting terms enter a time step"
    - Marker temperature and pressure evaluate $F_m$, clamped viscosity `etatotalm`, apparent heat capacity `rhocptotalm`, and effective conductivity `ktotalm` on each rock marker (`compute_marker_properties!`).
    - Marker viscosities and densities project onto basic and pressure nodes by harmonic and arithmetic averaging; `ktotalm` projects arithmetically onto `KX` and `KY` thermal faces (while `:fixed` surface mode also retains uncut rock-only `KXu` and `KYu` faces for $Q_\mathrm{metric}$).
    - `solve_thermal_energy!` solves the implicit heat equation with variable `rhocptotalm` and face conductivities, followed by subgrid thermal relaxation using each marker's `ktotalm` and `rhocptotalm`.

Full `[melting]` parameter types, defaults, and bounds appear in [Configuration Schema](../reference/config_schema.md#melting).

**Where this is checked.** `test/test_soft_turbulence.jl` and [Magma Ocean Conductivity](../validation/magma_ocean_conductivity.md) verify $C^1$ onset, monotonicity, and $N_x = 65, 129$ magma-ocean temperature plateaus.
