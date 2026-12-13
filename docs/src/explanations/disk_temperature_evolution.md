# Protoplanetary Disk Evolution

Ambient nebular gas sets the outer radiative boundary temperature, surface back-pressure, and snowline volatile inventory of a forming planetesimal.
Depending on birth epoch and orbital distance, circumstellar gas follows one of three thermal histories:
- Monotonic viscous cooling after cloud infall ends.
- A cold-to-hot-to-cold trajectory from cloud collapse through peak accretion.
- Complete dispersal into vacuum solar radiative equilibrium.

This chapter documents the disk thermal laws, snowline bisection solver, dispersal transition, and Stefan-Boltzmann radiative coupling in `src/physics/disk_venting.jl` ([Configuration Schema](../reference/config_schema.md#disk)).

---

## Evolutionary Stages and Configuration Modes

How does the thermal environment around a growing planetesimal evolve from protostellar cloud collapse to disk clearing?
Circumstellar disks pass through three physical regimes before photoevaporation removes the gas:
1. **Class 0 ($t \lesssim 0.05$ to $0.1\;\text{Myr}$).** A rotationally supported disk assembles inside a cold infalling molecular-cloud envelope ([Ulrich, 1976](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Shu, 1977](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Visser et al., 2009](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)).
2. **Class I ($0.1 \lesssim t \lesssim 0.5\;\text{Myr}$).** Envelope infall and viscous shear heat the midplane to peak temperatures, pushing the water-ice sublimation front ($T_\mathrm{sub} = 170\;\text{K}$) outward ([Drążkowska and Dullemond, 2018](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References)).
3. **Class II ($0.5 \lesssim t \lesssim 5$ to $10\;\text{Myr}$).** Mass accretion decays as a viscous power law ([Lynden-Bell and Pringle, 1974](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Hartmann et al., 1998](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)), cooling the midplane toward passive flared irradiation ([Chiang and Goldreich, 1997](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)) as the snowline retreats inward.

By default, `disk.enabled = false` and `disk.model = :fixed`, so `compute_disk_temperature` returns constant `disk.t_ambient = 170.0 K` (unknown `model` symbols throw `ArgumentError` when `disk.enabled = true`).

**Where this is checked.** `test/test_geometry_radiation.jl` and [Disk Radiation](../reference/benchmarks/disk_radiation.md).

---

## Algebraic Midplane Temperature Formulations

### Monotonic Viscous Clearing (`model = :monotonic`)

For runs starting after envelope infall ends, `:monotonic` models viscous accretion decay toward passive stellar irradiation above molecular-cloud floor $T_\mathrm{cloud}$ (`disk.t_cloud = 30.0 K`; [Chambers, 2009](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Johansen et al., 2015](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Drążkowska and Alibert, 2017](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)):

$$T_\mathrm{disk}(t, r, M_\star) = \max\!\left(T_\mathrm{cloud},\,\left[T_\mathrm{irr}(r, M_\star)^4 + \max\!\left(0,\,T_\mathrm{peak}(r, M_\star)^4 - T_\mathrm{irr}(r, M_\star)^4\right)\left(1 + \frac{t}{t_\mathrm{visc}(M_\star)}\right)^{-\gamma}\right]^{1/4}\right)$$

Here $r$ is orbital distance in $\text{AU}$ (`orbital_distance_au = 2.5`), $M_\star$ is stellar mass in $M_\odot$ (`stellar_mass_msun = 1.0`), $\gamma = 1.4$ (`disk.gamma`), and $t_\mathrm{visc}(M_\star) = t_{\mathrm{visc},0}(M_\star/M_\odot)^{0.30}$ (`t_visc_0_myr = 0.25 Myr`, `p_m_visc_decay = 0.30`).
Clamping $T_\mathrm{peak}^4 - T_\mathrm{irr}^4$ at zero avoids negative viscous excess at wide radii where flared irradiation exceeds viscous heating.

**Where this is checked.** `test/test_geometry_radiation.jl` and [Disk Radiation](../reference/benchmarks/disk_radiation.md).

### Two-Stage Buildup and Clearing (`model = :class1_to_class2`)

Model `:class1_to_class2` (alias `:class0_to_class2`) spans disk buildup, accretion peak, and viscous clearing in one closed-form curve.
The function `compute_disk_temperature` combines emerging stellar irradiation $T_{\mathrm{eff,irr}}(t)$ with non-monotonic accretion factor $f_\mathrm{acc}(t)$ ([Drążkowska and Dullemond, 2018](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References); [Williams et al., 2026](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)):

$$T_\mathrm{disk}(t, r, M_\star) = \max\!\left(T_\mathrm{cloud},\,\left[T_{\mathrm{eff,irr}}(t)^4 + \max\!\left(0,\,T_\mathrm{peak}^4 - T_\mathrm{irr}^4\right)f_\mathrm{acc}(t)\right]^{1/4}\right)$$

$$f_\mathrm{acc}(t) = \left(1 + \frac{\alpha}{\gamma}\right)\frac{(t/t_\mathrm{peak})^\alpha}{1 + (\alpha/\gamma)(t/t_\mathrm{peak})^{\alpha + \gamma}}, \qquad T_{\mathrm{eff,irr}}(t)^4 = T_\mathrm{cloud}^4 + \left(T_\mathrm{irr}^4 - T_\mathrm{cloud}^4\right)g_\star(t)$$

Here $g_\star(t) = 1 - e^{-t/\tau_\star}$ is the envelope clearing weight ($\tau_\star = 0.8\,t_\mathrm{peak}$), and for $t \le 0$ both $f_\mathrm{acc} = 0$ and $T_{\mathrm{eff,irr}} = T_\mathrm{cloud} = 30.0\;\text{K}$.
With infall rise exponent $\alpha = 2.0$ (`disk.alpha`) and decay exponent $\gamma = 1.4$, $f_\mathrm{acc}$ peaks at $f_\mathrm{acc}(t_\mathrm{peak}) = 1$ and decays as $(1 + \gamma/\alpha)(t/t_\mathrm{peak})^{-\gamma}$ at late times.
Because $g_\star(t_\mathrm{peak}) = 1 - e^{-1.25} \approx 0.7135 < 1$, incomplete envelope clearing keeps $T_\mathrm{disk}(t_\mathrm{peak})$ slightly below $T_\mathrm{peak}$ whenever $T_\mathrm{peak} \ge T_\mathrm{irr} > T_\mathrm{cloud}$.

**Where this is checked.** `test/test_geometry_radiation.jl` and [Disk Radiation](../reference/benchmarks/disk_radiation.md).

### Radial Scaling Laws and Outermost Snowline Bisection

Both disk models share power-law scalings in $r$ and $M_\star$ calibrated against flared passive disks ([Chiang and Goldreich, 1997](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)), viscous $\alpha$-disks ([Shakura and Sunyaev, 1973](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Bell et al., 1997](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)), and collapse suites ([Shu, 1977](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Williams et al., 2026](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)):

$$T_\mathrm{irr}(r, M_\star) = T_{\mathrm{irr,1AU}}\left(\frac{M_\star}{M_\odot}\right)^{0.25}\left(\frac{r}{1\;\text{AU}}\right)^{-3/7}, \qquad T_\mathrm{peak}(r, M_\star) = T_{\mathrm{peak,1AU}}\left(\frac{M_\star}{M_\odot}\right)^{0.30}\left(\frac{r}{1\;\text{AU}}\right)^{-0.75}$$

$$t_\mathrm{peak}(r, M_\star) = t_{\mathrm{peak,1AU}}\left(\frac{M_\star}{M_\odot}\right)^{0.40}\left(\frac{r}{1\;\text{AU}}\right)^{0.25}$$

Defaults are $T_{\mathrm{irr,1AU}} = 150.0\;\text{K}$ (`t_irr_1au`, `q_irr = 3/7`, `p_m_irr = 0.25`), $T_{\mathrm{peak,1AU}} = 520.0\;\text{K}$ (`t_peak_1au`, `q_visc = 0.75`, `p_m_visc = 0.30`), and $t_{\mathrm{peak,1AU}} = 0.12\;\text{Myr}$ (`t_peak_time_1au_myr`, `p_r_t = 0.25`, `p_m_t = 0.40`).

To locate the water snowline without trapping on inner turning points, `compute_snowline_radius` scans 200 log-spaced radii inward from $100\;\text{AU}$ to $0.05\;\text{AU}$ for the outermost crossing of $T_\mathrm{sub} = 170.0\;\text{K}$ (distinct from $160.0\;\text{K}$ pebble condensation `accretion.T_snowline_cond`).
Bisection then refines the root until $|T_\mathrm{mid} - T_\mathrm{sub}| < 10^{-4}$ or $r_\mathrm{hi} - r_\mathrm{lo} < 10^{-4}\;\text{AU}$.

![Protoplanetary Disk Temperature Evolution and Snowline Dynamics](../assets/disk_temperature_multidistance_multimass.png)

*Four-panel diagnostic of `:class1_to_class2` midplane temperatures and snowline migration: (A) solar-mass curves over $r \in [0.5, 5.0]\;\text{AU}$, (B) early $0$ to $0.6\;\text{Myr}$ infall buildup and peak, (C) stellar-mass sweep $M_\star \in \{0.1, 0.3, 1.0, 2.0\}\,M_\odot$ at $2.5\;\text{AU}$, and (D) outward expansion and inward retreat of the $170\;\text{K}$ water snowline.*

**Where this is checked.** `test/test_geometry_radiation.jl` and [Disk Radiation](../reference/benchmarks/disk_radiation.md).

---

## Disk Dispersal, Solar Equilibrium, and Radiative Coupling

Over $1$ to $5\;\text{Myr}$, photoevaporation clears nebular gas and exposes the planetesimal to space vacuum and direct stellar radiation.
When `disk.dispersal_active = true` (default `false`), `compute_disk_dispersal_weight` evaluates the sigmoid $w_\mathrm{disp}(t) = [1 + \exp(-(t_\mathrm{Myr} - t_\mathrm{disp})/\Delta t_\mathrm{disp})]^{-1}$ (`t_dispersal_myr = 3.0`, `dt_dispersal_myr = 0.1`, exponent clamped to $[-100, 100]$).
The function `compute_ambient_conditions` blends nebular state $(T_\mathrm{disk}, P_{\mathrm{amb,disk}})$ into vacuum state $(T_\mathrm{eq}, P_{\mathrm{amb,space}})$:

$$T_\mathrm{amb}(t) = \left(1 - w_\mathrm{disp}(t)\right)T_\mathrm{disk}(t) + w_\mathrm{disp}(t)T_\mathrm{eq}, \qquad P_\mathrm{amb}(t) = \left(1 - w_\mathrm{disp}(t)\right)P_{\mathrm{amb,disk}} + w_\mathrm{disp}(t)P_{\mathrm{amb,space}}$$

Defaults are `disk.p_amb_disk = 10.0 Pa` and `disk.p_amb_space = 1.0e-4 Pa`.
Unless overridden by finite positive `disk.t_eq_custom` (default `NaN`), fast-rotator vacuum equilibrium temperature is $T_\mathrm{eq} = [(1 - A)L_\star/(16\pi\sigma_\mathrm{SB} d^2)]^{1/4}$ with Bond albedo `disk.albedo` $= A = 0.06$ ($T_\mathrm{eq} \approx 166.8\;\text{K}$ at $2.7\;\text{AU}$ around $1\,L_\odot$; coupled Guillot atmospheres use `atmosphere.albedo = 0.20`).

At rock-air grid faces of spacing $\Delta$, `compute_radiation_htc` linearizes Stefan-Boltzmann cooling $F_\mathrm{rad} = \varepsilon\sigma_\mathrm{SB}(T_\mathrm{surf}^4 - T_\mathrm{amb}^4) = h_\mathrm{rad}(T_\mathrm{surf} - T_\mathrm{amb})$ via $h_\mathrm{rad} = \varepsilon\sigma_\mathrm{SB}(T_\mathrm{surf}^2 + T_\mathrm{amb}^2)(T_\mathrm{surf} + T_\mathrm{amb})$ (`thermodynamics.emissivity` $= \varepsilon = 0.9$; non-positive temperatures return $0$, and $\varepsilon \notin [0, 1]$ throws `DomainError`).
Interface conductivity combines half-cell rock conduction and radiative exchange in series as $k_\mathrm{interface} = 2 k_\mathrm{rock} h_\mathrm{rad}\Delta / (2 k_\mathrm{rock} + h_\mathrm{rad}\Delta) \le 2 k_\mathrm{rock}$ ([Gerya, 2019](../reference/bibliography.md#Primary-References)).

**Known limit.** In `compute_ambient_conditions`, post-dispersal $T_\mathrm{eq}$ evaluates at $L_\star = 1\,L_\odot$ unless a custom stellar equilibrium temperature is supplied via `disk.t_eq_custom`.

**Where this is checked.** `test/test_geometry_radiation.jl` and `test/test_venting_thermodynamics.jl`.
