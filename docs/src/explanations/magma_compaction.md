# Buoyant Silicate Melt Percolation and Matrix Compaction

Silicate melt is less dense than solid mantle rock, so partial melting in a planetesimal interior drives magma upward through the crystal mush.
Melt can collect in sills below cold rock and release water and latent heat as it cools.

!!! warning "Known limit of the compaction pressure"
    Do not use `magma_transport.compaction_active`.
    Leave both `compaction_active` and `eruption_active` at their default value of `false`.
    The code defines compaction pressure as rock pressure minus melt pressure.
    Both the melt velocity and the eruption condition use it with the opposite sign, as if it were melt overpressure.
    Start a new run with both options off if you used this pressure term.
    The code warns once per start when `compaction_active = true`, even if magma transport is off.
    With magma transport off, the setting has no effect on the melt flux.
    The warning checks the current settings only.
    A forced restart with both options off cannot undo melt movement in the saved state.
    With `launch.jl` or `run_simulation(path)`, look for the warning in `Erebus_run.log` in the output directory.
    File buffering can delay its appearance.
    With `run_simulation(cfg)` or `simulation_loop(cfg)`, the warning goes to the active Julia logger.
    Neither call creates `Erebus_run.log`.
    The flow of pore water uses pore pressure directly and does not use this term.

Silicate phase boundaries and magma-ocean turbulent conductivity appear in [Silicate Melting & Soft Turbulence](rock_melting.md).
Configuration parameters appear in [Configuration Schema](../reference/config_schema.md#magma_transport).

---

## Two-Phase Conservation and McKenzie Matrix Compaction

As buoyant magma filters upward through interconnected grain boundaries, the surrounding solid framework must compact inward at depth and dilate where melt accumulates overhead.
Viscous resistance of the solid matrix to that volume change creates a dynamic compaction pressure $P_\mathrm{comp} = P_s - P_m$ whose gradient adds to or opposes buoyancy ([McKenzie, 1984](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Scott and Stevenson, 1986](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)):

$$F_m\left(\mathbf{v}_m - \mathbf{v}_s\right) = -\frac{k_m}{\eta_m}\left(\nabla P_m - \rho_m\mathbf{g}\right), \qquad P_\mathrm{comp} = -\zeta_m\left(\nabla\cdot\mathbf{v}_s\right)$$

Here $F_m$ is the silicate melt volume fraction, $\mathbf{v}_m - \mathbf{v}_s$ is the melt-to-solid filtration velocity, $k_m$ is melt permeability in $\text{m}^2$, $\eta_m$ is magma viscosity ($10\;\text{Pa}\cdot\text{s}$ by default), and $\zeta_m$ is the solid matrix bulk viscosity.
The compaction length $\delta_c$, the distance over which the solid matrix supports pressure gradients by viscous compaction, is clamped between 100 m and 50 km by default.
The mean compaction length is a diagnostic only and affects neither the melt flux nor the eruption test.
A positive $P_\mathrm{comp}$ means that the rock pressure $P_s$ exceeds the melt pressure $P_m$.

!!! details "Two-phase continuity equations, bulk viscosity, and compaction-length bounds"
    In a closed two-phase model, the phase balances $\partial_t(1 - F_m) + \nabla\cdot[(1 - F_m)\mathbf{v}_s] = -\Gamma_m$ and $\partial_t F_m + \nabla\cdot(F_m\mathbf{v}_m) = \Gamma_m$ sum to $\nabla\cdot[(1 - F_m)\mathbf{v}_s + F_m\mathbf{v}_m] = 0$.
    In Erebus, the solid velocity comes from the flow of rock and water.
    The melt does not enter that divergence calculation, which uses spherical face weights when `geometry.spherical_flow = true`.
    For buoyant melt, the buoyancy term points against gravity.
    With compaction active, the code adds the face component of $-k_m\nabla P_\mathrm{comp}/(\eta_m F_m)$ above the residual melt fraction in both directions.
    Substituting $P_m = P_s - P_\mathrm{comp}$ into Darcy's law above gives the opposite sign for this term.
    The bulk viscosity and compaction length are $\zeta_m = \xi_\mathrm{bulk}\eta_s/\max(F_m, \phi_{\min,\mathrm{bulk}})$ (`bulk_viscosity_ratio = 1.0`, `min_bulk_porosity = 0.005`) and $\delta_c = \mathrm{clamp}(\sqrt{[(\zeta_m + \tfrac{4}{3}\eta_s)/\eta_m]k_m}, 100, 50000)\;\text{m}$.

**Where this is checked.** `test/test_magma_transport.jl` checks the pressure calculation.
Its eruption case expects a blocked face to open under excess rock pressure.
This test checks the implemented sign and cannot establish that melt overpressure drives eruption.
[Spherical Compaction](../validation/spherical_compaction.md) tests water flow.
Neither establishes the direction of the magma flux driven by compaction pressure.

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
- **Eruption** can reopen a blocked face when the donor's rock pressure exceeds its melt pressure by more than the tensile strength (10 MPa by default).
  This is the wrong sign for an eruption driven by melt overpressure.
- **Exsolution** can transfer excess water from silicate melt to the pore fluid ([Volatile Solubility & Cold Venting](degassing_and_venting.md)).

**Known limit.** Carbon, nitrogen and sulfur stay on the marker during these transfers.
The melt transport step does not carry the dissolved volatile inventories, including water, with the melt.

### Dissipation, Sensible Heat, and Sill Crystallization

Migrating and freezing magma couples back into the thermal solver through three energy pathways: viscous dissipation of buoyant ascent energy, optional donor-to-receiver sensible heat advection, and latent heat release when intruded magma cools and crystallizes inside subliquidus host rock.
Freezing sills buffer local temperatures near the melting interval and conduct heat into overlying wet chondritic crust, driving contact serpentine dehydration and hydrothermal circulation ([Ice, Hydration & Hydrothermal Flow](hydration_and_hydrothermal.md)).

!!! details "Ponding, eruption, sensible heat, and energy-capped crystallization formulas"
    With `ponding_active = true`, melt cannot enter a cell below the silicate solidus unless eruption overrides the block.
    Ponding and freezing use the zero-pressure solidus and liquidus, while marker melting includes a pressure correction that defaults to zero.
    The eruption test requires `compaction_active = true` and compares the donor pressure $P_\mathrm{comp}$ with `magma_transport.tensile_strength`.
    During segregation, water can enter pores only with active magma transport, `exsolution_active = true`, active volatiles and magma degassing off.
    Marker projection can also transfer water when melting is active and melt is present, even with magma transport off.
    That calculation also requires active volatiles and magma degassing off.
    The gas creates pore space while the solid volume stays constant.
    Once porosity reaches its upper limit $\phi_{\max}$ (`poroelasticity.phimax`), the remaining water stays in the melt.

    Only the mobile melt fraction $F_\mathrm{mob} = \max(F_m - \phi_\mathrm{residual}, 0)$ can leave the donor cell.
    The code limits each transfer by the melt available in the donor and the capacity of the receiver.
    With `segregation_heating = true`, the heat release per unit volume is $\Psi_\mathrm{seg} = \max(\rho_s - \rho_m, 0)\,g\,\lVert\mathbf{q}\rVert$ in W/m³.
    Here $\rho_s$ and $\rho_m$ are the solid and melt densities (kg/m³), and $g$ is the gravitational acceleration (m/s²).
    Each component of $\mathbf{q}$ (m/s) averages the magnitudes of the realised melt volume fluxes per unit area across opposite faces.

    The energy transfer per unit thickness (J/m) from sensible heat transport is $\Delta E_\mathrm{sens} = \Delta m\, c_{p,\mathrm{melt}}(T_\mathrm{donor} - T_\mathrm{rec})$.
    Here $\Delta m$ is the melt mass per unit thickness (kg/m) and the temperatures refer to the donor and receiver (K).
    The defaults are `sensible_heat_transport = false` and a melt specific heat $c_{p,\mathrm{melt}} = 1200\;\mathrm{J/(kg\,K)}$ (`cp_melt`).

    With `latent_crystallization = true` (the default), melt below the liquidus can freeze and release heat into `Q_lat`.
    The cell weight $w_c$ is the sum of the rock marker weights.
    Each marker contributes its out-of-plane length (m) in spherical geometry or a unit weight in planar geometry.
    The weighted melt amount after transport is $V_\mathrm{melt} = w_c F_m$.
    Its equilibrium value $V_\mathrm{eq}$ is $w_c$ times the equilibrium melt fraction at the cell temperature.
    The excess is $V_\mathrm{excess} = \max(0, V_\mathrm{melt} - V_\mathrm{eq})$.
    With `sill_cooling_active = false`, only the net inflow can freeze in this substep.
    With sill cooling active, the melt relaxes toward equilibrium over `crystallization_timescale` (default $10^6$ s).
    The heat needed to raise the cell temperature $T_\mathrm{cell}$ to the liquidus $T_\mathrm{liq}$ limits the amount that can freeze.
    The upper bound is $V_{\mathrm{freeze},\max} = \rho_s c_{p,\mathrm{sil}}(T_\mathrm{liq} - T_\mathrm{cell})w_c/(\rho_m L_m)$.
    Here $c_{p,\mathrm{sil}} = 1000\;\mathrm{J/(kg\,K)}$ is the silicate specific heat and $L_m$ is the latent heat of fusion (J/kg).
    The analytical solution for an intrusive sheet ([Jaeger, 1957](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)) tests heat diffusion at constant heat capacity in `test/test_sill_cooling.jl`.
    It does not test the cap on the amount of melt that can freeze.

**Where this is checked.** `test/test_sill_cooling.jl` and `test/test_magma_transport.jl`.
