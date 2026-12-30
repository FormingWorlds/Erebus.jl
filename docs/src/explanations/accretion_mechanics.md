# Planetesimal Accretion Mechanics

A growing planetesimal gains mass by aerodynamic pebble capture, mutual planetesimal collisions, or a prescribed growth schedule, and its growth rate controls interior melting and volatile layering.
Each time step converts the newly accreted mass into a concentric 3-D spherical shell of outer rock markers stamped with their arrival time.
Early interior shells lock in live $^{26}\mathrm{Al}$ and can melt and differentiate into a metallic core and silicate mantle.
Late outer shells arrive after $^{26}\mathrm{Al}$ decay and remain cold, unmelted volatile-rich lids ([Merk et al., 2002](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References); [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References)).

Domain doubling for multi-order radius growth appears in [Telescoping Domain Dynamics](telescoping_domain.md), and configuration keys appear in [Configuration Schema](../reference/config_schema.md#accretion).

---

## Disk Headwind and Settled Pebble Layers

Radial gas pressure gradients partially support the protoplanetary disk against stellar gravity, causing nebular gas to orbit slightly slower than a solid planetesimal on a Keplerian orbit.
A Keplerian seed therefore experiences a steady azimuthal gas headwind while millimeter-to-centimeter pebbles settle toward the disk midplane against turbulent stirring ([Youdin and Lithwick, 2007](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)):

$$H_\mathrm{peb} = H_g\sqrt{\frac{\alpha_\mathrm{turb}}{\alpha_\mathrm{turb} + \mathrm{St}}}$$

Here $H_\mathrm{peb}$ is the vertical pebble scale height in m, $H_g$ is the gas pressure scale height in m, $\alpha_\mathrm{turb}$ is the dimensionless turbulent diffusivity, and $\mathrm{St}$ is the dimensionless pebble Stokes number (aerodynamic stopping time multiplied by Keplerian orbital frequency).
Tightly coupled dust ($\mathrm{St} \ll \alpha_\mathrm{turb}$) stays lofted throughout the gas column, whereas decoupled pebbles ($\mathrm{St} \gg \alpha_\mathrm{turb}$) settle into a dense, thin midplane sheet whose supply fades to zero once the gas disk disperses.

!!! details "Orbital kinematics, headwind speed, and pebble surface density defaults"
    In `src/accretion.jl` (`accretion.active = false` by default; `disk.orbital_distance_au` $= a$, `disk.stellar_mass_msun` $= M_\star$), $\Omega_K = \sqrt{GM_\star/a^3}$, $v_K = \sqrt{GM_\star/a}$, isothermal sound speed $c_s = \sqrt{k_B T_\mathrm{gas}/(\mu m_p)}$ ($\gamma = 1.0$, $\mu = 2.34$), and $H_g = c_s/\Omega_K$ set pressure-support parameter $\eta = 1.5(c_s/v_K)^2$ and headwind speed $v_\mathrm{hw} = \eta v_K = 1.5 c_s^2/v_K$.
    Defaults `stokes_number = 0.05`, `alpha_turbulence = 1.0e-3`, `Sigma_peb_0 = 50.0 kg/m^2`, and `p_peb = 1.0` set $\Sigma_\mathrm{peb}(a) = f_\mathrm{disk}\,\Sigma_{\mathrm{peb},0}(a/\text{AU})^{-p_\mathrm{peb}}$ and midplane density $\rho_\mathrm{peb} = \Sigma_\mathrm{peb}/(\sqrt{2\pi}H_\mathrm{peb})$, where `disk.dispersal_active = true` scales $f_\mathrm{disk} = \max(0, 1 - w_\mathrm{disp})$ (zeroed for $w_\mathrm{disp} \ge 1 - 10^{-4}$).

**Where this is checked.** `test/test_accretion.jl` and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Zero-dimensional-accretion-laws,-pebble-transitions,-and-telescoping-invariants).

---

## Single-Regime and Multi-Stage Growth Laws

### Pebble Capture, Safronov Collisions, and Analytical Schedules

Gas drag and gravitational focusing govern solid growth over six orders of magnitude in body mass through four selectable growth families:
- **Bondi aerodynamic pebble capture** governs low-mass seeds whose gravity bends headwind-swept pebble trajectories inside the Bondi gas-drag radius ([Ormel and Klahr, 2010](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).
- **Hill shear pebble capture** applies once the body's Bondi radius exceeds its Hill radius, so tidal Keplerian shear controls pebble inflow ([Lambrechts and Johansen, 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).
- **Safronov planetesimal collisions** capture a swarm of neighboring solid bodies, boosted from pure geometric cross-section into runaway gravitational focusing when the body's surface escape speed exceeds the swarm velocity dispersion ([Safronov, 1972](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Chambers, 2006](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).
- **Analytical growth schedules** prescribe constant mass flux, linear radius growth, or exponential mass e-folding for controlled parameter studies.

Both pebble laws take the smaller of two geometric limits.
Three-dimensional midplane capture applies while the capture cross-section fits inside the vertical pebble layer, and two-dimensional sheet capture takes over once the capture radius reaches roughly 1.6 pebble scale heights and sweeps the full pebble column.

!!! details "Capture radii, Bondi-to-Hill transition mass, and analytical mode constants"
    Both pebble branches evaluate $\dot{M} = \min(\dot{M}_\mathrm{2D}, \dot{M}_\mathrm{3D})$, crossing from 3-D to 2-D at $r_\mathrm{acc} = 2\sqrt{2/\pi}\,H_\mathrm{peb} \approx 1.60\,H_\mathrm{peb}$:
    - `:pebble_bondi`: $r_{\mathrm{acc},B} = \min(R_H, 2\sqrt{(\mathrm{St}/\Omega_K)(GM/v_\mathrm{hw})})$, $\dot{M}_{B,\mathrm{2D}} = 2 c_\mathrm{bondi} r_{\mathrm{acc},B}\Sigma_\mathrm{peb} v_\mathrm{hw}$, $\dot{M}_{B,\mathrm{3D}} = \pi c_\mathrm{bondi} r_{\mathrm{acc},B}^2\rho_\mathrm{peb} v_\mathrm{hw}$ (`c_bondi = 1.0`).
    - `:pebble_hill` (default `accretion.mode`): $r_{\mathrm{acc},H} = R_H\,\mathrm{St}^{1/3}$, $\dot{M}_{H,\mathrm{2D}} = 2 c_\mathrm{hill} r_{\mathrm{acc},H}\Sigma_\mathrm{peb}(\Omega_K R_H)$, $\dot{M}_{H,\mathrm{3D}} = \pi c_\mathrm{hill} r_{\mathrm{acc},H}^2\rho_\mathrm{peb}(\Omega_K R_H)$ (`c_hill = 1.0`).
    - `:pebble_auto`: switches from `:pebble_bondi` to `:pebble_hill` at $M_\mathrm{trans} = \sqrt{1/3}\,v_\mathrm{hw}^3/(G\Omega_K)$.
    - `:safronov`: $\dot{M}_\mathrm{saf} = \pi R^2\Sigma_\mathrm{pl}\Omega_K(1 + 2\Theta)$ with Safronov number $\Theta = GM/(R\sigma_v^2)$ (`Sigma_pl_0 = 100.0 kg/m^2`, `v_disp_kms = 0.1 km/s`).
    - Analytical schedules: `:constant_rate` ($1.5\times 10^6\;\text{kg/s}$), `:linear_radius` ($5\times 10^{-10}\;\text{m/s}$), and `:exponential` ($\dot{M} = M/\tau_\mathrm{growth}$, `tau_growth_myr = 0.5 Myr`).

**Where this is checked.** `test/test_accretion.jl` and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Zero-dimensional-accretion-laws,-pebble-transitions,-and-telescoping-invariants).

### Aerodynamic Onset, Pebble Isolation, and Multi-Stage Growth

Realistic embryo growth from a streaming-instability seed to a planetary core passes through three consecutive mass regimes separated by two physical thresholds:
1. **Sub-onset collisional growth ($M < M_\mathrm{onset}$).** Gas streamlines deflect pebbles around small planetesimals, leaving mutual Safronov collisions to build the seed up to the pebble-accretion onset mass ([Visser and Ormel, 2016](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Liu et al., 2019](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).
2. **Rapid pebble accretion ($M_\mathrm{onset} \le M < M_\mathrm{iso}$).** Once gravity overcomes gas-streamline deflection, Bondi and Hill pebble capture rapidly grow the embryo.
3. **Post-isolation giant-impact tail ($M \ge M_\mathrm{iso}$).** A massive embryo carves a partial gap in the gas disk whose outer pressure bump halts inward pebble drift at the pebble isolation mass, returning growth to planetesimal and embryo collisions ([Lambrechts et al., 2014](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Bitsch et al., 2018](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).

Cubic Hermite smoothing blends the accretion rate continuously across both mass thresholds so adaptive time-stepping encounters no discontinuous jumps.

!!! details "Onset and isolation mass formulas and smoothstep blending cases"
    Unless overridden by finite `M_onset` or `M_iso` (`NaN` by default), $M_\mathrm{onset} = f_\mathrm{onset} v_\mathrm{hw}^3\,\mathrm{St}/(G\Omega_K)$ (`f_onset = 1.0`) and $M_\mathrm{iso} = f_\mathrm{iso} M_\star(c_s/v_K)^3$ (`f_iso = 0.5`).
    Under `accretion.mode = :multistage`, `stage1_mode` (`:safronov`), `stage2_mode` (`:pebble_auto`, adding $w_\mathrm{disp}\dot{M}_3$ during disk dispersal), and `stage3_mode` (`:safronov`) blend via cubic Hermite `smoothstep` (`transition_smoothing = true`, nominal half-width `transition_width` $= w_\mathrm{nom} = 0.10 \in [0, 0.5]$) in four cases: sharp switching when off or $w_\mathrm{nom} = 0$; Stage 1-to-2 only when $M_\mathrm{iso}$ is non-positive or `NaN`; direct Stage 1-to-3 around $M_\mathrm{iso}$ when $M_\mathrm{iso} \le M_\mathrm{onset}$; and two non-overlapping windows of half-width $w_\mathrm{eff} = \min(w_\mathrm{nom}, (M_\mathrm{iso} - M_\mathrm{onset})/[2(M_\mathrm{iso} + M_\mathrm{onset})])$ when $M_\mathrm{onset} < M_\mathrm{iso}$.

**Where this is checked.** `test/test_multistage_accretion.jl` and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Zero-dimensional-accretion-laws,-pebble-transitions,-and-telescoping-invariants).

---

## Spherical Shell Conversion and Onion-Shell Layering

### Exact 3-D Shell Volume Mapping and Adaptive Step Rollback

At each time step during the active accretion window, the mass increment $\Delta M$ maps onto an exact 3-D spherical shell thickness $\Delta R$ at bulk accreted density $\rho_\mathrm{bulk}$ until growth reaches either the target radius or target mass cap:

$$\Delta R = \left(R^3 + \frac{3\,\Delta M}{4\pi\rho_\mathrm{bulk}}\right)^{1/3} - R$$

Here $R$ is the current planetesimal radius in m.
Sticky-air markers lying inside the new outer radius convert in place into porous crust markers carrying the current accretion timestamp.
If markers store a metal fraction, its value in the new rock sets the [aluminium-26 concentration](redox_partitioning_mineralogy.md#Heat-from-aluminium-when-iron-reacts) of its silicate.
If the adaptive mechanical or thermal controller cuts the trial time step inside the outer nonlinear loop, the step snapshot rolls back and restores any excess outer markers to sticky air ([Model Overview](model_overview.md#Outer-Iteration-and-Timestep-Control)).

!!! details "Cancellation-safe shell arithmetic, target caps, and rollback functions"
    In `src/accretion.jl` and `src/simulation/steps/accrete.jl` (`t_start_myr = 0.0`, `t_duration_myr = 2.0`, `rho_bulk = 3000.0 kg/m^3`), growth halts at whichever cap binds first between `R_target` ($50.0\;\text{km}$, $\approx 1.57\times 10^{18}\;\text{kg}$) and `M_target` ($10^{20}\;\text{kg}$), evaluated via `expm1`/`log1p` arithmetic to avoid floating-point cancellation when $\Delta R \ll R$.
    `advance_accretion_boundary!` converts `tm == 3` markers inside $r \le R + \Delta R$ to `tm = 2` (`phi_accreted = 0.35`, `Xfe_bulk_accreted = 0.10`, $t_\mathrm{acc} = \max(t, t_\mathrm{start})$), and `reconcile_accretion_timestep!` reverts excess markers when `simulation_loop` retries a smaller $\Delta t$ (up to three passes).

**Where this is checked.** `test/test_accretion.jl` and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Progressive-icy-planetesimal-accretion,-telescoping-parity,-and-cold-lid).

### Impact Heating, Snowline Hydration, and Onion-Shell Thermal Structure

Incoming solids release gravitational potential energy (plus any hyperbolic approach kinetic energy) upon impact, warming newly accreted shells above the ambient disk temperature ([Sramek et al., 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)):

$$T_\mathrm{accreted} = T_\mathrm{amb} + \frac{h_\mathrm{impact}}{c_p}\left(\frac{GM}{R} + \frac{1}{2}v_\infty^2\right)$$

Here $T_\mathrm{amb}$ is the ambient disk or space temperature in K, $G$ is the gravitational constant, $M$ and $R$ are the current planetesimal mass in kg and radius in m, $h_\mathrm{impact}$ is the retained impact-heat fraction, $c_p$ is the rock specific heat capacity in $\text{J/(kg}\cdot\text{K)}$, and $v_\infty$ is the asymptotic approach speed in m/s.
Impact heating is negligible on 50 km planetesimals (less than 2 K), but becomes substantial once embryos grow past 1000 km.

When snowline composition coupling is active, shells accreted below the 160 K water-ice condensation threshold arrive wet and hydrated, whereas shells accreted inside a hot inner disk arrive dry.
Combined with the 0.717 Myr half-life of $^{26}\mathrm{Al}$, protracted growth builds onion-shell bodies whose early-formed cores melt and degas beneath cold, hydrated, unmelted outer crusts.

!!! details "Default impact and snowline composition parameters"
    Defaults are `v_inf = 0.0 m/s`, `h_impact = 0.5`, and `cp_rock = 1000.0 J/(kg K)`.
    With `accretion.snowline_coupling = true` (default) and `T_snowline_cond = 160.0 K`, cold shells ($T_\mathrm{amb} \le T_\mathrm{cond}$) initialize wet (`XWsolid_wet = 0.40`, `XH2O_wet_wtpct = 10.0`) and warm shells initialize dry (`XWsolid_dry = 0.0`, `XH2O_dry_wtpct = 0.1`, plus trace C, N, S and optional `evaluate_disk_volatile_condensation` ices), while $^{26}\mathrm{Al}$ heating decays globally with mean life $\tau \approx 1.034\;\text{Myr}$.

**Where this is checked.** `test/test_accretion.jl` and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Progressive-icy-planetesimal-accretion,-telescoping-parity,-and-cold-lid).
