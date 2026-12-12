# Buoyant Silicate Melt Percolation and Matrix Compaction

How does buoyant liquid silicate magma rise through deformable solid rock, pond or erupt beneath a cold chondritic crust, and freeze or release volatiles on the way?
When `magma_transport.active = true` (default `false`), `Erebus.jl` evolves melt migration with an operator-split, volume-conserving drift-flux solver in 3-D spherical weights.
Melt ascent speed blends Darcy percolation with hindered crystal settling, and optional closures add matrix-compaction overpressure (`compaction_active`), subsolidus sill ponding and eruption, volatile exsolution, and crystallization latent heat.

Silicate melting thermodynamics and magma-ocean soft-turbulence conductivity appear in [Silicate Melting & Soft Turbulence](rock_melting.md).

---

## Two-Phase Conservation and Darcy-McKenzie Compaction

How do buoyant density contrast and viscous matrix squeezing drive silicate melt filtration?
The short answer: buoyant melt rises under gravity $(\rho_s - \rho_m)\mathbf{g}$ while viscous matrix compaction or dilation generates dynamic compaction pressure $P_\mathrm{comp} = -\zeta_m(\nabla\cdot\mathbf{v}_s)$ whose gradient aids or opposes upward percolation ([McKenzie, 1984](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Scott and Stevenson, 1986](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).

For silicate melt volume fraction $F_m$ (liquid velocity $\mathbf{v}_m$, solid velocity $\mathbf{v}_s$, constant phase densities $\rho_s > \rho_m$, and melting rate $\Gamma_m$ in $\text{s}^{-1}$), two-phase volume conservation satisfies:

$$\frac{\partial (1 - F_m)}{\partial t} + \nabla\cdot\!\left[(1 - F_m)\mathbf{v}_s\right] = -\Gamma_m, \qquad \frac{\partial F_m}{\partial t} + \nabla\cdot\!\left(F_m\mathbf{v}_m\right) = \Gamma_m$$

Summing both equations gives $\nabla\cdot((1 - F_m)\mathbf{v}_s + F_m\mathbf{v}_m) = 0$.
Relative filtration satisfies Darcy's law with melt permeability $k_m$ in $\text{m}^2$, melt viscosity $\eta_m$ (`magma_transport.eta_melt`, default $10.0\;\text{Pa}\cdot\text{s}$), matrix shear viscosity $\eta_s$ in $\text{Pa}\cdot\text{s}$, and dynamic compaction pressure $P_\mathrm{comp} = P_s - P_m$ in $\text{Pa}$:

$$F_m(\mathbf{v}_m - \mathbf{v}_s) = -\frac{k_m}{\eta_m}\left(\nabla P_m - \rho_m\mathbf{g}\right), \qquad P_\mathrm{comp} = -\zeta_m(\nabla\cdot\mathbf{v}_s)$$

Under lithostatic solid support ($\nabla P_s \approx \rho_s\mathbf{g}$), the net driving force is $(\rho_s - \rho_m)\mathbf{g} - \nabla P_\mathrm{comp}$ (`magma_transport.compaction_active`, default `false`; $\nabla\cdot\mathbf{v}_s$ uses spherical face weights when `geometry.spherical_flow = true`).
Matrix bulk viscosity $\zeta_m$ in $\text{Pa}\cdot\text{s}$ and clamped compaction length $\delta_c$ in $\text{m}$ (spanning tens of metres in crystal-rich mush to tens of kilometres in partially molten mantles) are ([McKenzie, 1984](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Scott and Stevenson, 1986](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)):

$$\zeta_m = \xi_\mathrm{bulk}\frac{\eta_s}{\max(F_m,\,\phi_{\min,\mathrm{bulk}})}, \qquad \delta_c = \mathrm{clamp}\!\left(\sqrt{\frac{\zeta_m + \frac{4}{3}\eta_s}{\eta_m}k_m},\,\delta_{c,\min},\,\delta_{c,\max}\right)$$

Defaults are $\xi_\mathrm{bulk} = 1.0$ (`bulk_viscosity_ratio`), $\phi_{\min,\mathrm{bulk}} = 0.005$ (`min_bulk_porosity`), and $[\delta_{c,\min}, \delta_{c,\max}] = [100, 50000]\;\text{m}$ (`compaction_length_min`, `compaction_length_max`); as $\zeta_m \to 0$ melt migration reduces to buoyant percolation, whereas beneath an impermeable cold lid compaction overpressure opposes ascent.

**Where this is checked.** `test/test_magma_transport.jl` and [Spherical Compaction](../validation/spherical_compaction.md).

---

## Migration Regimes and Conservative Drift-Flux Subcycling

### Darcy Percolation, Crystal Settling, and Smoothstep Blending

How does melt segregation speed change as a crystal framework disaggregates into a magma suspension?
The short answer: segregation transitions smoothly over $[F_\mathrm{perc\_end}, F_\mathrm{settle\_start}] = [0.35, 0.45]$ from porous McKenzie percolation below disaggregation to Richardson-Zaki hindered Stokes crystal settling above disaggregation.

Note the `[magma_transport]` threshold ordering (opposite to `[coreformation]`): `validate_config` enforces $\phi_\mathrm{residual} < F_\mathrm{perc\_end} \le \phi_\mathrm{crit} \le F_\mathrm{settle\_start} \le \phi_\mathrm{pack}$ (`0.01 < 0.35 <= 0.40 <= 0.45 <= 1.0`, throwing `ArgumentError` on violation, while `silicate_melt_segregation_velocity` throws `DomainError` unless $0 < F_\mathrm{perc\_end} \le F_\mathrm{settle\_start} \le 1$).
1. **Porous Darcy percolation ($F_m \le F_\mathrm{perc\_end} = 0.35$).** $\mathbf{v}_\mathrm{perc} = -[k_m(F_m)/(\eta_m F_m)](\rho_s - \rho_m)\mathbf{g}$, with piecewise McKenzie permeability (`k_melt_ref = 1e-11 m^2`, `phi0 = 0.10`, `perm_exponent` $n = 3.0$):

$$k_m(F_m) = \begin{cases} 0, & F_m \le \phi_\mathrm{residual} \\ k_0\left[(F_m - \phi_\mathrm{residual})/(\phi_0 - \phi_\mathrm{residual})\right]^n, & \phi_\mathrm{residual} < F_m \le \phi_\mathrm{crit} \\ k_\mathrm{crit} + k_0(F_m - \phi_\mathrm{crit})/(\phi_0 - \phi_\mathrm{residual}), & F_m > \phi_\mathrm{crit} \end{cases}$$

2. **Hindered crystal settling ($F_m \ge F_\mathrm{settle\_start} = 0.45$).** Crystals of radius $r_\mathrm{grain}$ (`1e-3 m`) settle while melt ascends at $\mathbf{v}_\mathrm{susp} = \mathbf{v}_\mathrm{Stokes} F_m^{n_h}$ (`hindered_exponent` $n_h = 2.0$; [Richardson and Zaki, 1954](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)) with $\mathbf{v}_\mathrm{Stokes} = -2 r_\mathrm{grain}^2(\rho_s - \rho_m)\mathbf{g}/(9\eta_m)$.
3. **Hermite blend ($0.35 < F_m < 0.45$).** $\mathbf{v}_\mathrm{seg} = (1 - w(\xi))\mathbf{v}_\mathrm{perc} + w(\xi)\mathbf{v}_\mathrm{susp}$ with $w(\xi) = 3\xi^2 - 2\xi^3$ and $\xi = (F_m - F_\mathrm{perc\_end})/(F_\mathrm{settle\_start} - F_\mathrm{perc\_end})$.

**Where this is checked.** `test/test_magma_transport.jl` verifies zero mobility below $\phi_\mathrm{residual}$, $C^1$ smoothstep blending, and `DomainError`/`ArgumentError` contracts.

### Spherical Drift-Flux Subcycling and Depletion Tracking

How does `apply_silicate_melt_segregation!` conserve 3-D spherical melt volume and prevent depleted mantle residues from remelting artificially?
The short answer: explicit CFL subcycling transports spherical shell-weighted cell melt inventories with donor/receiver limiters, redistributes increments onto markers proportionally to $w_\mathrm{3D} = 2r_m$, and tracks cumulative extraction or enrichment in $F_\mathrm{extract}[m] \in [-1, 1]$.

To avoid $10^{20}$ viscosity ill-conditioning in the monolithic Stokes-Darcy matrix, `apply_silicate_melt_segregation!` subcycles $\partial_t(\rho_m F_m) + \nabla\cdot(\rho_m F_m\mathbf{v}_\mathrm{seg}) = -\dot{M}_\mathrm{cryst}$ up to `max_subcycles = 2000` under $\Delta t_\mathrm{sub} \le \texttt{cfl\_melt}\cdot\min(\Delta x/|v_{x,\mathrm{seg}}|, \Delta y/|v_{y,\mathrm{seg}}|)$ (`cfl_melt = 0.5`).
Markers carry $w_{\mathrm{3D},m} = 2r_m$ (`spherical_metric = true`), multidimensional flux limiters keep cells within $[\phi_\mathrm{residual}W_\mathrm{cell}, \phi_\mathrm{pack}W_\mathrm{cell}]$, and global $\sum_m F_m w_{\mathrm{3D},m}$ is conserved to $< 10^{-12}$.
With `track_depletion = true` (default), marker melt fraction updates as $F_m[m] = \mathrm{clamp}(F_\mathrm{eq}(T, P) - F_\mathrm{extract}[m], 0, 1)$, where $F_\mathrm{extract}[m] > 0$ records melt-depleted donor residue and $F_\mathrm{extract}[m] < 0$ records melt-enriched sills.

**Where this is checked.** `test/test_magma_transport.jl` tests 3-D spherical melt conservation and depletion tracking.

---

## Sill Ponding, Eruption, Exsolution, and Crystallization

### Subsolidus Sill Ponding, Overpressure Release, and Volatile Exsolution

What happens when ascending magma hits a cold subsolidus chondritic lid or decompresses toward the surface?
The short answer: `ponding_active` blocks melt faces entering subsolidus cells so magma accumulates in sub-crustal sills, while `eruption_active` reopens any subsolidus face whose donor compaction pressure exceeds `magma_transport.tensile_strength` ([Fu and Elkins-Tanton, 2014](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
Decompression simultaneously exsolves oversaturated dissolved volatiles into pore fluid.

- **Subsolidus ponding (`magma_transport.ponding_active`, default `false`).** Zeroes the face segregation velocity ($u_f = 0$) on any cell face whose downstream receiver cell has $T_\mathrm{cell} < T_\mathrm{solidus}$.
- **Per-face overpressure release (`magma_transport.eruption_active`, default `false`).** Requires `compaction_active = true` (`ArgumentError` otherwise).
  On a ponded subsolidus face, if the upstream donor cell's compaction overpressure satisfies $P_{\mathrm{comp,donor}} > \sigma_{t,\mathrm{magma}}$ (`magma_transport.tensile_strength`, default $10^7\;\text{Pa}$, independent of `materials.tenssolidm` $= 6\times 10^7\;\text{Pa}$), the face block lifts and melt ascends into the lid.
- **Decompression volatile exsolution (`magma_transport.exsolution_active`, default `true`).** Rising melt whose dissolved $\mathrm{H_2O}$, $\mathrm{CO}$, $\mathrm{CO_2}$, $\mathrm{CH_4}$, $\mathrm{N}$, or $\mathrm{S}$ exceeds shallow equilibrium solubility transfers $\Delta w_v = w_v(P_\mathrm{deep}) - w_{v,\mathrm{eq}}(P_\mathrm{shallow}, T)$ into marker pore fluid, feeding surface venting ([Degassing & Cold Venting](degassing_and_venting.md)).

**Where this is checked.** `test/test_magma_transport.jl` and `test/test_sill_cooling.jl`.

### Sensible Heat, Sill Crystallization Kinetics, and Hydrothermal Coupling

How do ascending and ponded melts heat surrounding crust and drive contact hydrothermal circulation?
The short answer: migrating melt deposits gravitational dissipation, pairwise donor-receiver sensible enthalpy, and energy-capped subliquidus crystallization latent heat into the thermal solve, buffering ponded sills on a freezing plateau.
Conductive cooling from sills warms overlying wet crust, raising $k_\mathrm{eff} = Nu\cdot k_\mathrm{cond}$ and generating dehydration fluid release `DQPF` that can pressurize contact aureoles to tensile hydrofracturing.

Three thermal terms couple melt migration to the P-node energy equation (where $w_c$ is the cell's spherical rock-marker weight sum, $m_\mathrm{melt}$ is weighted cell melt inventory, $\Delta m_\mathrm{net}$ is substep net melt inflow, and $T_\mathrm{cell}$ is cell temperature):
1. **Gravitational dissipation (`segregation_heating = true`).** Accumulates $\Psi_\mathrm{seg} = (\rho_s - \rho_m)g F_m\|\mathbf{v}_\mathrm{seg}\|$ into $Q_\mathrm{seg}$.
2. **Pairwise sensible heat (`sensible_heat_transport = false` default, `cp_melt = 1200 J/(kg K)`).** Discretizes $Q_\mathrm{sens} = -\nabla\cdot\mathbf{H}_\mathrm{sens}$ ($\mathbf{H}_\mathrm{sens} = \rho_m c_{p,\mathrm{melt}} F_m\mathbf{v}_\mathrm{seg}(T_\mathrm{melt} - T_\mathrm{ref})$) via pairwise donor-receiver exchange $\Delta E_\mathrm{sens} = \Delta m_\mathrm{melt} c_{p,\mathrm{melt}}(T_\mathrm{donor} - T_\mathrm{rec})$ with exact global energy cancellation.
3. **Subliquidus crystallization (`latent_crystallization = true` default).** Cell equilibrium melt capacity is $m_\mathrm{eq} = w_c\,\mathrm{clamp}((T_\mathrm{cell} - T_\mathrm{sol})/(T_\mathrm{liq} - T_\mathrm{sol}), 0, 1)$ (`[melting] T_solidus`, `T_liquidus`, `L_melt`, `rho_melt`), leaving excess $m_\mathrm{excess} = \max(0, m_\mathrm{melt} - m_\mathrm{eq})$.
   With `sill_cooling_active = false` (default), cells freeze incoming excess $\min(\Delta m_\mathrm{net}, m_\mathrm{excess})$ when $\Delta m_\mathrm{net} > 0$; with `sill_cooling_active = true`, cells freeze $m_\mathrm{excess}$ immediately ($\tau_\mathrm{cryst} = 0$) or kinetically as $\min(m_\mathrm{excess}, m_\mathrm{excess}\Delta t_\mathrm{sub}/\tau_\mathrm{cryst})$ (`crystallization_timescale`, default $10^6\;\text{s}$).
   Freezing is capped by sensible capacity to reach the liquidus, $m_{\mathrm{freeze},\max} = \rho_s c_{p,\mathrm{sil}}(T_\mathrm{liq} - T_\mathrm{cell})w_c/(\rho_m L_m)$ ($c_{p,\mathrm{sil}} = 1000\;\text{J/(kg}\cdot\text{K)}$), updates $T_\mathrm{cell}$ during subcycling, and adds $(\rho_m(m_\mathrm{freeze}/w_c)L_m/\Delta t_\mathrm{sub})(\Delta t_\mathrm{sub}/\Delta t)$ to the shared `Q_lat` grid.

Conductive heat loss from cooling sills into wet host rock drives overlying Rayleigh-Darcy convection and contact serpentine dehydration ([Ice, Hydration & Hydrothermal Flow](hydration_and_hydrothermal.md)).
Full `[magma_transport]` defaults and bounds appear in [Configuration Schema](../reference/config_schema.md#magma_transport).

**Where this is checked.** `test/test_sill_cooling.jl` and `test/test_magma_transport.jl`.
