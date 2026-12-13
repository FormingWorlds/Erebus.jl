# Buoyant Silicate Melt Percolation and Matrix Compaction

Silicate melt is less dense than solid mantle rock, so partial melting in a planetesimal interior drives magma upward through the crystal mush.
Ascending melt can compact the deforming rock matrix behind it, pond in sills beneath a cold unmelted chondritic crust, fracture through the lid when overpressured, and release volatiles and latent heat as it cools.

Silicate phase boundaries and magma-ocean turbulent conductivity appear in [Silicate Melting & Soft Turbulence](rock_melting.md).
Configuration parameters appear in [Configuration Schema](../reference/config_schema.md#magma_transport).

---

## Two-Phase Conservation and McKenzie Matrix Compaction

As buoyant magma filters upward through interconnected grain boundaries, the surrounding solid framework must compact inward at depth and dilate where melt accumulates overhead.
Viscous resistance of the solid matrix to that volume change creates a dynamic compaction pressure $P_\mathrm{comp} = P_s - P_m$ whose gradient adds to or opposes buoyancy ([McKenzie, 1984](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Scott and Stevenson, 1986](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)):

$$F_m\left(\mathbf{v}_m - \mathbf{v}_s\right) = -\frac{k_m}{\eta_m}\left(\nabla P_m - \rho_m\mathbf{g}\right), \qquad P_\mathrm{comp} = -\zeta_m\left(\nabla\cdot\mathbf{v}_s\right)$$

Here $F_m$ is the silicate melt volume fraction, $\mathbf{v}_m - \mathbf{v}_s$ is the melt-to-solid filtration velocity, $k_m$ is melt permeability in $\text{m}^2$, $\eta_m$ is magma viscosity ($10\;\text{Pa}\cdot\text{s}$ by default), and $\zeta_m$ is the solid matrix bulk viscosity.
The compaction length $\delta_c$, the distance over which the solid matrix supports pressure gradients by viscous compaction, is clamped between 100 m and 50 km by default.
Beneath an impermeable cold lid, positive compaction overpressure slows incoming magma and can build tensile stress toward dike eruption.

!!! details "Two-phase continuity equations, bulk viscosity, and compaction-length bounds"
    In `magma_transport.active = true` (default `false`), phase conservation $\partial_t(1 - F_m) + \nabla\cdot[(1 - F_m)\mathbf{v}_s] = -\Gamma_m$ and $\partial_t F_m + \nabla\cdot(F_m\mathbf{v}_m) = \Gamma_m$ sum to $\nabla\cdot[(1 - F_m)\mathbf{v}_s + F_m\mathbf{v}_m] = 0$.
    Under lithostatic solid support ($\nabla P_s \approx \rho_s\mathbf{g}$), net driving force is $(\rho_s - \rho_m)\mathbf{g} - \nabla P_\mathrm{comp}$ (`compaction_active = false` by default; $\nabla\cdot\mathbf{v}_s$ uses spherical face weights when `geometry.spherical_flow = true`), with $\zeta_m = \xi_\mathrm{bulk}\eta_s/\max(F_m, \phi_{\min,\mathrm{bulk}})$ (`bulk_viscosity_ratio = 1.0`, `min_bulk_porosity = 0.005`) and $\delta_c = \mathrm{clamp}(\sqrt{[(\zeta_m + \tfrac{4}{3}\eta_s)/\eta_m]k_m}, 100, 50000)\;\text{m}$.

**Where this is checked.** `test/test_magma_transport.jl` and [Spherical Compaction](../validation/spherical_compaction.md).

---

## Migration Regimes and Spherical Drift-Flux Subcycling

### Porous Percolation, Crystal Settling, and Smooth Blending

Ascending silicate melt passes through three mobility regimes as melt fraction grows:
1. **Immobile residual film ($F_m \le 1\%$).** Trace melt stays trapped along grain triple junctions.
2. **Porous McKenzie percolation ($1\% < F_m \le 35\%$).** Interconnected melt filters upward through the stress-supporting crystal framework under cubic permeability scaling.
3. **Hindered crystal settling ($F_m \ge 45\%$).** The crystal framework disaggregates near 40 % melt, and above 45 % melt solid millimeter-sized crystals settle downward while liquid magma rises around them ([Richardson and Zaki, 1954](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).

A smooth cubic Hermite blend joins porous percolation and hindered crystal settling across the 35 % to 45 % disaggregation band without velocity kinks.

### Explicit 3-D Spherical Subcycling and Residue Depletion

Solving $10\;\text{Pa}\cdot\text{s}$ magma filtration implicitly inside a $10^{19}\;\text{Pa}\cdot\text{s}$ cold rock crust would make the monolithic Stokes matrix severely ill-conditioned.
Instead, an operator-split finite-volume drift-flux subcycler advances melt migration explicitly in 3-D spherical shell weights, conserving global spherical melt volume to machine precision.
Each rock marker also tracks cumulative melt extraction or enrichment so drained mantle restites do not artificially regenerate fresh melt on the next thermal step, while melt-enriched shallow sills retain their accumulated magma budget.

!!! details "Piecewise permeability, threshold ordering, CFL subcycling, and depletion update"
    In `[magma_transport]`, `validate_config` enforces $\phi_\mathrm{residual} < F_\mathrm{perc\_end} \le \phi_\mathrm{crit} \le F_\mathrm{settle\_start} \le \phi_\mathrm{pack}$ (`0.01 < 0.35 <= 0.40 <= 0.45 <= 1.0`, opposite to `[coreformation]`).
    Percolation $\mathbf{v}_\mathrm{perc} = -[k_m(F_m)/(\eta_m F_m)](\rho_s - \rho_m)\mathbf{g}$ uses $k_m = k_0[(F_m - \phi_\mathrm{residual})/(\phi_0 - \phi_\mathrm{residual})]^3$ up to $\phi_\mathrm{crit}$ and linear continuation $k_\mathrm{crit} + k_0(F_m - \phi_\mathrm{crit})/(\phi_0 - \phi_\mathrm{residual})$ above (`k_melt_ref = 1e-11 m^2`, `phi0 = 0.10`); settling uses $\mathbf{v}_\mathrm{susp} = -[2 r_\mathrm{grain}^2(\rho_s - \rho_m)\mathbf{g}/(9\eta_m)]F_m^2$ (`r_grain = 1e-3 m`, `hindered_exponent = 2.0`), blended by $w(\xi) = 3\xi^2 - 2\xi^3$.

    `apply_silicate_melt_segregation!` subcycles up to `max_subcycles = 2000` at `cfl_melt = 0.5` with $w_{\mathrm{3D},m} = 2r_m$ (3-D melt conservation $< 10^{-12}$); with `track_depletion = true` (default), markers evaluate $F_m[m] = \mathrm{clamp}(F_\mathrm{eq}(T,P) - F_\mathrm{extract}[m], 0, 1)$ ($F_\mathrm{extract}[m] \in [-1, 1]$).

**Where this is checked.** `test/test_magma_transport.jl`.

---

## Sill Ponding, Eruption, and Crystallization Energetics

### Subsolidus Sill Ponding, Lid Eruption, and Decompression Exsolution

When rising magma encounters a cold subsolidus chondritic lid, three optional shallow processes govern whether the melt stalls, erupts, or degasses ([Fu and Elkins-Tanton, 2014](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)):
- **Subsolidus sill ponding** halts upward melt percolation at any cell face whose overlying neighbor lies below the silicate solidus, pooling magma into shallow sub-crustal sills.
- **Overpressure dike eruption** re-opens a blocked subsolidus face whenever matrix compaction overpressure in the ponded sill exceeds the magmatic tensile fracture threshold ($10\;\text{MPa}$ by default), allowing magma to intrude into the cold lid.
- **Decompression volatile exsolution** releases dissolved water, carbon, nitrogen, and sulfur into mobile pore fluid whenever rising melt ascends to lower pressures where equilibrium solubility drops below its deep volatile load ([Volatile Solubility & Cold Venting](degassing_and_venting.md)).

### Dissipation, Sensible Heat, and Sill Crystallization

Migrating and freezing magma couples back into the thermal solver through three energy pathways: viscous dissipation of buoyant ascent energy, optional donor-to-receiver sensible heat advection, and latent heat release when intruded magma cools and crystallizes inside subliquidus host rock.
Freezing sills buffer local temperatures near the melting interval and conduct heat into overlying wet chondritic crust, driving contact serpentine dehydration and hydrothermal circulation ([Ice, Hydration & Hydrothermal Flow](hydration_and_hydrothermal.md)).

!!! details "Ponding, eruption, sensible heat, and energy-capped crystallization formulas"
    `ponding_active = true` (default `false`) zeroes face speed $u_f = 0$ into cells with $T_\mathrm{cell} < T_\mathrm{solidus}$; `eruption_active = true` (requires `compaction_active = true`) lifts that block when $P_{\mathrm{comp,donor}} > \sigma_{t,\mathrm{magma}}$ (`magma_transport.tensile_strength = 1e7 Pa`); and `exsolution_active = true` (default) transfers oversaturated $\Delta w_v = w_v(P_\mathrm{deep}) - w_{v,\mathrm{eq}}(P_\mathrm{shallow}, T)$ to pore fluid.

    Thermal coupling combines viscous dissipation $\Psi_\mathrm{seg} = (\rho_s - \rho_m)g F_m\|\mathbf{v}_\mathrm{seg}\|$ (`segregation_heating = true`), pairwise sensible exchange $\Delta E_\mathrm{sens} = \Delta m_\mathrm{melt} c_{p,\mathrm{melt}}(T_\mathrm{donor} - T_\mathrm{rec})$ (`sensible_heat_transport = false` default, `cp_melt = 1200 J/(kg K)`), and subliquidus freezing (`latent_crystallization = true` default) of excess melt $m_\mathrm{excess} = \max(0, m_\mathrm{melt} - m_\mathrm{eq})$ (either incoming inflow when `sill_cooling_active = false`, or kinetic relaxation over `crystallization_timescale = 1e6 s` when `true`), capped by $m_{\mathrm{freeze},\max} = \rho_s c_{p,\mathrm{sil}}(T_\mathrm{liq} - T_\mathrm{cell})w_c/(\rho_m L_m)$ into `Q_lat` and verified against the 1-D analytical error-function intrusive sheet solution ([Jaeger, 1957](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)) in `test/test_sill_cooling.jl`.

**Where this is checked.** `test/test_sill_cooling.jl` and `test/test_magma_transport.jl`.
