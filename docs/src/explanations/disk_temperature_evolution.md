# Protoplanetary Disk Evolution

Ambient nebular gas sets the outer radiative boundary temperature, surface back-pressure, and volatile snowline inventory of a forming planetesimal.
Depending on birth epoch and orbital distance, the surrounding gas disk follows one of three thermal histories:
- Monotonic cooling as viscous accretion decays after cloud infall ends.
- A cold-to-hot-to-cold trajectory from early cloud collapse through peak infall heating and late clearing.
- Complete gas dispersal into vacuum solar radiative equilibrium.

This chapter explains the disk midplane temperature laws, snowline tracking, gas dispersal transition, and surface radiative heat transfer ([Configuration Schema](../reference/config_schema.md#disk)).

---

## Evolutionary Stages of the Gas Disk

How does the thermal environment around a growing planetesimal change from protostellar cloud collapse to disk clearing?
Circumstellar disks pass through three physical regimes before photoevaporation removes the gas:
1. **Class 0 (first 0.05 to 0.1 Myr).** A rotationally supported disk assembles inside a cold, optically thick infalling molecular-cloud envelope near 30 K ([Ulrich, 1976](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Shu, 1977](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Visser et al., 2009](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)).
2. **Class I (roughly 0.1 to 0.5 Myr).** Rapid envelope infall and viscous shear heat the inner midplane to peak temperatures, pushing the 170 K water-ice sublimation front outward ([Drążkowska and Dullemond, 2018](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References)).
3. **Class II (roughly 0.5 to 10 Myr).** Mass accretion onto the star decays as a viscous power law ([Lynden-Bell and Pringle, 1974](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Hartmann et al., 1998](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)), cooling the midplane toward passive stellar irradiation ([Chiang and Goldreich, 1997](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)) as the snowline retreats inward.

By default, time-dependent disk evolution is turned off and the ambient boundary holds a constant 170 K temperature.

!!! details "Configuration switches (`src/physics/disk_venting.jl`)"
    By default, `disk.enabled = false` and `disk.model = :fixed`, so `compute_disk_temperature` returns constant `disk.t_ambient = 170.0 K` (unknown `disk.model` symbols throw `ArgumentError` when `disk.enabled = true`).

**Where this is checked.** `test/test_geometry_radiation.jl` and [Disk Radiation](../reference/benchmarks/disk_radiation.md).

---

## Midplane Temperature Laws and Snowline Migration

### Monotonic Viscous Cooling and Two-Stage Infall-to-Clearing

For runs starting after molecular-cloud infall ends, the monotonic viscous model combines passive stellar irradiation with a decaying viscous heating excess in fourth-power radiative flux balance above the cold molecular-cloud floor ([Chambers, 2009](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Johansen et al., 2015](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Drążkowska and Alibert, 2017](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)):

$$T_\mathrm{disk}(t) = \max\!\left(T_\mathrm{cloud},\,\left[T_\mathrm{irr}^4 + \max\!\left(0,\,T_\mathrm{peak}^4 - T_\mathrm{irr}^4\right)\left(1 + \frac{t}{t_\mathrm{visc}}\right)^{-\gamma}\right]^{1/4}\right)$$

Here $T_\mathrm{cloud}$ is the ambient cloud floor (30 K), $T_\mathrm{irr}$ is the passive flared-disk irradiation temperature, $T_\mathrm{peak}$ is the initial viscous midplane peak temperature, $t_\mathrm{visc}$ is the viscous decay timescale, and $\gamma$ is the power-law cooling exponent.

For runs starting during protostellar infall, the two-stage buildup-and-clearing model starts at the 30 K cloud floor, rises smoothly to a viscous accretion peak as the obscuring envelope clears, and then decays onto the same late Class II passive irradiation curve ([Drążkowska and Dullemond, 2018](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References); [Williams et al., 2026](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)).

!!! details "Exact `:monotonic` and `:class1_to_class2` equations and defaults"
    At orbital distance $r$ in AU (`orbital_distance_au = 2.5`) and stellar mass $M_\star$ in $M_\odot$ (`stellar_mass_msun = 1.0`), `disk.model = :monotonic` uses `disk.t_cloud = 30.0 K`, `disk.gamma = 1.4`, and $t_\mathrm{visc}(M_\star) = t_{\mathrm{visc},0}(M_\star/M_\odot)^{0.30}$ (`t_visc_0_myr = 0.25 Myr`, `p_m_visc_decay = 0.30`), clamping $T_\mathrm{peak}^4 - T_\mathrm{irr}^4$ at zero so flared outer radii never subtract heat.

    Under `disk.model = :class1_to_class2` (alias `:class0_to_class2`), `compute_disk_temperature` evaluates $T_\mathrm{disk} = \max(T_\mathrm{cloud}, [T_{\mathrm{eff,irr}}(t)^4 + \max(0, T_\mathrm{peak}^4 - T_\mathrm{irr}^4)f_\mathrm{acc}(t)]^{1/4})$ with $f_\mathrm{acc}(t) = (1 + \alpha/\gamma)(t/t_\mathrm{peak})^\alpha / [1 + (\alpha/\gamma)(t/t_\mathrm{peak})^{\alpha+\gamma}]$ (`disk.alpha = 2.0`, $f_\mathrm{acc} = 0$ for $t \le 0$) and envelope clearing $T_{\mathrm{eff,irr}}(t)^4 = T_\mathrm{cloud}^4 + (T_\mathrm{irr}^4 - T_\mathrm{cloud}^4)(1 - e^{-t/\tau_\star})$ ($\tau_\star = 0.8\,t_\mathrm{peak}$).
    Because $1 - e^{-1.25} \approx 0.7135 < 1$, incomplete envelope clearing at $t = t_\mathrm{peak}$ keeps $T_\mathrm{disk}(t_\mathrm{peak})$ slightly below $T_\mathrm{peak}$ whenever $T_\mathrm{peak} \ge T_\mathrm{irr} > T_\mathrm{cloud}$.

**Where this is checked.** `test/test_geometry_radiation.jl` and [Disk Radiation](../reference/benchmarks/disk_radiation.md).

### Radial Scaling Laws and Water Snowline Tracking

Both temperature histories scale smoothly with orbital distance and host stellar mass according to flared passive-disk and viscous $\alpha$-disk theory ([Shakura and Sunyaev, 1973](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Shu, 1977](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Bell et al., 1997](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Chiang and Goldreich, 1997](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions); [Williams et al., 2026](../reference/bibliography.md#Protoplanetary-Disks-and-Boundary-Conditions)).
Viscous heating drops more steeply with distance from the star than passive stellar grazing irradiation, so viscous shear dominates the hot inner disk while stellar light dominates the cold outer disk.
Around a solar-mass star at 1 AU, passive irradiation defaults to 150 K, peak viscous heating reaches 520 K, and the infall peak arrives at 0.12 Myr (later at wider orbits and around more massive stars).

Because non-monotonic infall heating can temporarily create an inner temperature inversion, the water-snowline tracker scans inward from the outer disk at 100 AU to locate the outermost radius where midplane temperature crosses the 170 K ice sublimation threshold, then refines that crossing by bisection.

![Protoplanetary Disk Temperature Evolution and Snowline Dynamics](../assets/disk_temperature_multidistance_multimass.png)

*Four-panel diagnostic of two-stage disk midplane temperatures and snowline migration: (A) solar-mass curves from 0.5 to 5.0 AU, (B) early 0 to 0.6 Myr infall buildup and peak, (C) stellar-mass sweep from 0.1 to 2.0 solar masses at 2.5 AU, and (D) outward sweep and inward retreat of the 170 K water snowline.*

!!! details "Power-law exponents and snowline bisection tolerances"
    Radial and stellar-mass power laws evaluate $T_\mathrm{irr} = 150.0(M_\star/M_\odot)^{0.25}(r/\text{AU})^{-3/7}\;\text{K}$ (`t_irr_1au`, `q_irr = 3/7`, `p_m_irr = 0.25`), $T_\mathrm{peak} = 520.0(M_\star/M_\odot)^{0.30}(r/\text{AU})^{-0.75}\;\text{K}$ (`t_peak_1au`, `q_visc = 0.75`, `p_m_visc = 0.30`), and $t_\mathrm{peak} = 0.12(M_\star/M_\odot)^{0.40}(r/\text{AU})^{0.25}\;\text{Myr}$ (`t_peak_time_1au_myr`, `p_r_t = 0.25`, `p_m_t = 0.40`).
    In `compute_snowline_radius`, 200 log-spaced radii from 100 AU down to 0.05 AU bracket the outermost crossing of $T_\mathrm{sub} = 170.0\;\text{K}$ (distinct from pebble condensation `accretion.T_snowline_cond = 160.0 K`), refined by bisection to $|T_\mathrm{mid} - T_\mathrm{sub}| < 10^{-4}$ or $\Delta r < 10^{-4}\;\text{AU}$.

**Where this is checked.** `test/test_geometry_radiation.jl` and [Disk Radiation](../reference/benchmarks/disk_radiation.md).

---

## Disk Dispersal and Surface Radiative Coupling

Over 1 to 5 Myr, stellar winds and photoevaporation clear the nebular gas, dropping ambient pressure from disk levels (10 Pa by default) to space vacuum ($10^{-4}$ Pa) and shifting ambient temperature smoothly onto fast-rotator solar radiative equilibrium (about 167 K at 2.7 AU around a solar-luminosity star).

At the planetary surface, outgoing heat must conduct through the outermost half-cell of rock and radiate across the boundary according to the Stefan-Boltzmann $T^4$ cooling law.
Linearizing that radiative flux against ambient temperature defines a radiative heat-transfer coefficient that combines in series with solid rock thermal conductivity ([Gerya, 2019](../reference/bibliography.md#Primary-References)).
When surface temperatures are cold, radiation limits heat loss; when magma reaches the surface, radiative conductance grows rapidly and solid conduction across the outer boundary layer becomes the bottleneck.

!!! details "Sigmoid dispersal blend, vacuum equilibrium, and series interface conductivity"
    When `disk.dispersal_active = true` (default `false`), `compute_disk_dispersal_weight` evaluates $w_\mathrm{disp}(t) = [1 + \exp(-(t_\mathrm{Myr} - t_\mathrm{disp})/\Delta t_\mathrm{disp})]^{-1}$ (`t_dispersal_myr = 3.0`, `dt_dispersal_myr = 0.1`, exponent clamped to $[-100, 100]$), blending $(T_\mathrm{disk}, P_\mathrm{amb,disk})$ into $(T_\mathrm{eq}, P_\mathrm{amb,space})$ (`p_amb_disk = 10.0 Pa`, `p_amb_space = 1.0e-4 Pa`) inside `compute_ambient_conditions`.
    Fast-rotator equilibrium is $T_\mathrm{eq} = [(1 - A)L_\star/(16\pi\sigma_\mathrm{SB} d^2)]^{1/4}$ with Bond albedo `disk.albedo = 0.06` (unless overridden by finite positive `disk.t_eq_custom`; coupled Guillot atmospheres use `atmosphere.albedo = 0.20`).

    At rock-air faces of grid spacing $\Delta$, `compute_radiation_htc` linearizes $F_\mathrm{rad} = \varepsilon\sigma_\mathrm{SB}(T_\mathrm{surf}^4 - T_\mathrm{amb}^4) = h_\mathrm{rad}(T_\mathrm{surf} - T_\mathrm{amb})$ via $h_\mathrm{rad} = \varepsilon\sigma_\mathrm{SB}(T_\mathrm{surf}^2 + T_\mathrm{amb}^2)(T_\mathrm{surf} + T_\mathrm{amb})$ (`thermodynamics.emissivity = 0.9`, returning $0$ for non-positive temperatures and throwing `DomainError` if $\varepsilon \notin [0, 1]$), yielding series conductivity $k_\mathrm{interface} = 2 k_\mathrm{rock} h_\mathrm{rad}\Delta / (2 k_\mathrm{rock} + h_\mathrm{rad}\Delta) \le 2 k_\mathrm{rock}$.

**Known limit.** Post-dispersal solar equilibrium in `compute_ambient_conditions` evaluates at $1\,L_\odot$ unless a custom stellar equilibrium temperature is set via `disk.t_eq_custom`.

**Where this is checked.** `test/test_geometry_radiation.jl` and `test/test_venting_thermodynamics.jl`.
