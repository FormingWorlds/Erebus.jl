# Planetesimal Accretion Mechanics

A growing planetesimal gains mass by pebble capture, mutual planetesimal collisions, or an analytical growth schedule, and that growth history controls interior melting and volatile layering.
When `accretion.active = true` (default `false`), `src/accretion.jl` and `src/simulation/steps/accrete.jl` convert each time step's mass gain into an exact 3-D spherical shell of outer rock markers with accretion timestamp $t_\mathrm{acc}$.
Early interior shells retain undecayed $^{26}\mathrm{Al}$ and can melt and differentiate.
Late outer shells inherit decayed $^{26}\mathrm{Al}$ and remain cold, unmelted lids ([Merk et al., 2002](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References); [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References)).

Domain doubling for multi-order radius growth appears in [Telescoping Domain Dynamics](telescoping_domain.md), and configuration keys appear in [Configuration Schema](../reference/config_schema.md#accretion).

---

## Orbital Kinematics and Settled Pebble Layers

Disk gas pressure gradients and turbulent pebble settling control the solid density encountered by an accreting seed at semi-major axis $a$ (`disk.orbital_distance_au`) around stellar mass $M_\star$ (`disk.stellar_mass_msun`).
Keplerian orbital frequency $\Omega_K$, circular speed $v_K$, isothermal sound speed $c_s$ ($\gamma = 1.0$, $\mu = 2.34$ proton masses $m_p$), and gas scale height $H_g$ are:

$$\Omega_K = \sqrt{\frac{G M_\star}{a^3}}, \qquad v_K = \sqrt{\frac{G M_\star}{a}}, \qquad c_s = \sqrt{\frac{\gamma k_B T_\mathrm{gas}}{\mu m_p}}, \qquad H_g = \frac{c_s}{\Omega_K}$$

Radial pressure support $\eta = 1.5(c_s/v_K)^2$ slows gas rotation to $v_\mathrm{gas} = (1 - \eta)v_K$, sweeping a Keplerian seed at headwind speed $v_\mathrm{hw} = \eta v_K = 1.5 c_s^2 / v_K$.
Pebbles with dimensionless Stokes number $\mathrm{St}$ (`stokes_number = 0.05`) settle against turbulent diffusivity $\alpha_\mathrm{turb}$ (`alpha_turbulence = 1.0e-3`; [Youdin and Lithwick, 2007](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)) into scale height $H_\mathrm{peb}$ and surface density $\Sigma_\mathrm{peb}(a)$:

$$H_\mathrm{peb} = H_g\sqrt{\frac{\alpha_\mathrm{turb}}{\alpha_\mathrm{turb} + \mathrm{St}}}, \qquad \Sigma_\mathrm{peb}(a) = f_\mathrm{disk}\,\Sigma_{\mathrm{peb},0}\left(\frac{a}{1\;\text{AU}}\right)^{-p_\mathrm{peb}}$$

Small Stokes numbers ($\mathrm{St} \ll \alpha_\mathrm{turb}$) keep pebbles well mixed ($H_\mathrm{peb} \to H_g$), whereas large Stokes numbers ($\mathrm{St} \gg \alpha_\mathrm{turb}$) concentrate pebbles into a thin midplane layer ($H_\mathrm{peb} \ll H_g$).
Defaults are `Sigma_peb_0 = 50.0 kg/m^2` and `p_peb = 1.0`, giving midplane density $\rho_\mathrm{peb} = \Sigma_\mathrm{peb}/(\sqrt{2\pi}H_\mathrm{peb})$.
When `disk.dispersal_active = true`, dispersal weight $w_\mathrm{disp}$ scales pebble supply by $f_\mathrm{disk} = \max(0, 1 - w_\mathrm{disp})$, dropping to $0$ at $w_\mathrm{disp} \ge 1 - 10^{-4}$.

**Where this is checked.** `test/test_accretion.jl`, [Planetesimal Accretion](../reference/benchmarks/planetesimal_accretion.md), and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Zero-dimensional-accretion-laws,-pebble-transitions,-and-telescoping-invariants).

---

## Single-Regime and Multi-Stage Accretion Laws

### Bondi and Hill Pebble Capture, Safronov Focusing, and Analytical Modes

How do aerodynamic pebble drag and gravitational focusing set the growth rate across planetesimal and embryo masses?
Gas drag captures pebbles inside the Bondi radius $R_B = GM/c_s^2$ or Hill sphere $R_H = a(M/[3M_\star])^{1/3}$ ([Ormel and Klahr, 2010](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Lambrechts and Johansen, 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).
Both pebble branches evaluate $\dot{M} = \min(\dot{M}_\mathrm{2D}, \dot{M}_\mathrm{3D})$, crossing from 3-D midplane capture to 2-D sheet capture at $r_\mathrm{acc} = 2\sqrt{2/\pi}\,H_\mathrm{peb} \approx 1.60\,H_\mathrm{peb}$:
- **Bondi regime (`:pebble_bondi`).** Capture radius $r_{\mathrm{acc},B} = \min(R_H, 2\sqrt{(\mathrm{St}/\Omega_K)(GM/v_\mathrm{hw})})$ sets $\dot{M}_{B,\mathrm{2D}} = 2 c_\mathrm{bondi} r_{\mathrm{acc},B}\Sigma_\mathrm{peb} v_\mathrm{hw}$ and $\dot{M}_{B,\mathrm{3D}} = \pi c_\mathrm{bondi} r_{\mathrm{acc},B}^2 \rho_\mathrm{peb} v_\mathrm{hw}$ (`c_bondi = 1.0`).
- **Hill regime (`:pebble_hill`, default `accretion.mode`).** Capture radius $r_{\mathrm{acc},H} = R_H\,\mathrm{St}^{1/3}$ at shear speed $\Omega_K R_H$ sets $\dot{M}_{H,\mathrm{2D}} = 2 c_\mathrm{hill} r_{\mathrm{acc},H}\Sigma_\mathrm{peb}(\Omega_K R_H)$ and $\dot{M}_{H,\mathrm{3D}} = \pi c_\mathrm{hill} r_{\mathrm{acc},H}^2 \rho_\mathrm{peb}(\Omega_K R_H)$ (`c_hill = 1.0`).
- **Safronov swarm focusing (`:safronov`).** Planetesimal density $\Sigma_\mathrm{pl}$ (`Sigma_pl_0 = 100.0 kg/m^2`), dispersion $\sigma_v$ (`v_disp_kms = 0.1 km/s`), and surface escape speed $v_\mathrm{esc} = \sqrt{2GM/R}$ yield $\dot{M}_\mathrm{saf} = \pi R^2 \Sigma_\mathrm{pl}\Omega_K(1 + 2\Theta)$ with $\Theta = GM/(R\sigma_v^2) = v_\mathrm{esc}^2/(2\sigma_v^2)$ ([Safronov, 1972](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Chambers, 2006](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).
  Fast swarms ($\sigma_v \gg v_\mathrm{esc}$) approach geometric capture ($\Theta \to 0$), whereas slow swarms ($\sigma_v \ll v_\mathrm{esc}$) enter runaway gravitational focusing ($1 + 2\Theta \approx 2\Theta$).
- **Analytical schedules.** `:constant_rate` ($\dot{M} = 1.5\times 10^6\;\text{kg/s}$ default), `:linear_radius` ($\dot{R} = 5\times 10^{-10}\;\text{m/s}$, integrated via exact shell mass), and `:exponential` ($\dot{M} = M/\tau_\mathrm{growth}$, `tau_growth_myr = 0.5 Myr`).

Modes `:pebble_bondi` and `:pebble_hill` apply one law at all masses, whereas `:pebble_auto` uses Bondi below $M_\mathrm{trans} = \sqrt{1/3}\,v_\mathrm{hw}^3/(G\Omega_K)$ and Hill at or above $M_\mathrm{trans}$.

**Where this is checked.** `test/test_accretion.jl` and [Planetesimal Accretion](../reference/benchmarks/planetesimal_accretion.md).

### Aerodynamic Onset, Pebble Isolation, and Multi-Stage Blending

Small seeds born from streaming instability suffer gas-streamline pebble deflection below onset mass $M_\mathrm{onset}$ ([Visser and Ormel, 2016](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Liu et al., 2019](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).
Massive embryos carve a radial gas pressure bump that halts pebble drift at isolation mass $M_\mathrm{iso}$ ([Lambrechts et al., 2014](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Bitsch et al., 2018](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)):

$$M_\mathrm{onset} = f_\mathrm{onset}\frac{v_\mathrm{hw}^3\,\mathrm{St}}{G\Omega_K}, \qquad M_\mathrm{iso} = f_\mathrm{iso}\,M_\star\left(\frac{c_s}{v_K}\right)^3$$

Defaults are `f_onset = 1.0` and `f_iso = 0.5`; a finite `M_onset` or `M_iso` replaces the formula value (`NaN` by default keeps the formula).
Setting `accretion.mode = :multistage` dispatches `stage1_mode` (`:safronov` default, $M < M_\mathrm{onset}$), `stage2_mode` (`:pebble_auto` default, adding $w_\mathrm{disp}\dot{M}_3$ from Stage 3 rate $\dot{M}_3$ during disk dispersal), and `stage3_mode` (`:safronov` default, $M \ge M_\mathrm{iso}$).
With `transition_smoothing = true` and nominal half-width `transition_width` $= w_\mathrm{nom} = 0.10 \in [0, 0.5]$, cubic Hermite `smoothstep` selects one of four cases:
1. Sharp switching when smoothing is off or $w_\mathrm{nom} = 0$.
2. Stage 1-to-2 smoothing only when $M_\mathrm{iso}$ is non-positive or `NaN`.
3. Direct Stage 1-to-3 smoothing around $M_\mathrm{iso}$ when $M_\mathrm{iso} \le M_\mathrm{onset}$.
4. Two non-overlapping windows of half-width $w_\mathrm{eff} = \min(w_\mathrm{nom}, (M_\mathrm{iso} - M_\mathrm{onset})/[2(M_\mathrm{iso} + M_\mathrm{onset})])$ when $M_\mathrm{onset} < M_\mathrm{iso}$.

**Where this is checked.** `test/test_multistage_accretion.jl`, [Multistage Accretion](../reference/benchmarks/multistage_accretion.md), and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Zero-dimensional-accretion-laws,-pebble-transitions,-and-telescoping-invariants).

---

## Spherical Shell Conversion, Impact Heating, and Timestep Synchronization

### Exact 3-D Shell Volume Mapping and Step Resynchronization

Each time step adds a thin spherical shell of new rock over the active overlap $[t, t + \Delta t] \cap [t_\mathrm{start}, t_\mathrm{start} + t_\mathrm{dur}]$ (`t_start_myr = 0.0`, `t_duration_myr = 2.0`).
Mass gain $\Delta M$ and shell thickness $\Delta R$ at bulk density $\rho_\mathrm{bulk}$ (`rho_bulk = 3000.0 kg/m^3`) halt at whichever cap binds first between `R_target` ($50\;\text{km}$, $\approx 1.57\times 10^{18}\;\text{kg}$) and `M_target` ($10^{20}\;\text{kg}$), evaluated via cancellation-safe `expm1`/`log1p` arithmetic equivalent to:

$$\Delta R = \left(R^3 + \frac{3\,\Delta M}{4\pi\rho_\mathrm{bulk}}\right)^{1/3} - R$$

The function `advance_accretion_boundary!` converts sticky-air markers (`tm == 3`) inside $r \le R + \Delta R$ into crust rock (`tm = 2`) with porosity `phi_accreted` (`0.35`), iron fraction `Xfe_bulk_accreted` (`0.10`), and timestamp $t_\mathrm{acc} = \max(t, t_\mathrm{start})$.
If adaptive velocity, displacement, or $\Delta T_{\max}$ limits shrink $\Delta t$ inside the outer loop, `simulation_loop` rolls back `StepSnapshot` up to three passes, and `reconcile_accretion_timestep!` restores any excess outer markers back to sticky air ([Model Overview](model_overview.md#Outer-Iteration-and-Timestep-Control)).

**Where this is checked.** `test/test_accretion.jl` and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Progressive-icy-planetesimal-accretion,-telescoping-parity,-and-cold-lid).

### Impact Heating, Snowline Coupling, and Onion-Shell Heating

Projectiles arriving with asymptotic speed $v_\infty$ (`v_inf = 0.0 m/s`) deliver specific impact energy $u_\mathrm{acc} = GM/R + \tfrac{1}{2}v_\infty^2$, warming newly accreted shells above ambient temperature $T_\mathrm{amb}$ ([Sramek et al., 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)):

$$T_\mathrm{accreted} = T_\mathrm{amb} + \frac{h_\mathrm{impact}\,u_\mathrm{acc}}{c_p}$$

Defaults are retention fraction `h_impact = 0.5` and heat capacity `cp_rock = 1000.0 J/(kg K)`.
With `accretion.snowline_coupling = true` (default), shells accreted at $T_\mathrm{amb} \le T_\mathrm{cond}$ (`T_snowline_cond = 160.0 K`) receive wet chondritic hydration (`XWsolid_wet = 0.40`, `XH2O_wet_wtpct = 10.0`).
Warmer inner-disk shells receive dry rock (`XWsolid_dry = 0.0`, `XH2O_dry_wtpct = 0.1`, plus trace C, N, S and optional multi-snowline ices via `evaluate_disk_volatile_condensation`).
Because $^{26}\mathrm{Al}$ heating decays globally as $Q(t) = Q_0 e^{-t/\tau}$ ($\tau \approx 1.034\;\text{Myr}$, $t_{1/2} \approx 0.717\;\text{Myr}$), protracted accretion builds hot differentiated interiors beneath cold volatile-rich outer shells.

**Where this is checked.** `test/test_accretion.jl` and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Progressive-icy-planetesimal-accretion,-telescoping-parity,-and-cold-lid).
