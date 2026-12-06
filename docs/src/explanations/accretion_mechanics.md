# Planetesimal Accretion Mechanics and Boundary Evolution

How does a planetesimal gain mass in `Erebus.jl`, and how does the solver turn that added mass into a larger, layered body?

`Erebus.jl` evaluates a mass accretion rate $\dot{M}$ from pebble capture, planetesimal collisions, or an analytical growth schedule, and converts each step increment into an outer spherical shell at bulk density $\rho_{\mathrm{bulk}}$.
Newly accreted markers start at the impact-heated surface temperature and carry a volatile inventory determined by the ambient disk temperature.
Early-accreted interior shells retain live $^{26}\mathrm{Al}$ and heat strongly, whereas late-accreted outer shells inherit decayed $^{26}\mathrm{Al}$ and stay cold.

For numerical benchmark comparisons and unit verification suites, see [Planetesimal Accretion Engine, Impact Heating, and Onion-Shell Structure](../reference/benchmarks/planetesimal_accretion.md) and [Multi-Stage Planetesimal Accretion Sequence](../reference/benchmarks/multistage_accretion.md).

---

## Orbital Kinematics and Disk Structure

At heliocentric semi-major axis $a$ around a central star of mass $M_\star$, the Keplerian orbital frequency and circular velocity are:

$$\Omega_K = \sqrt{\frac{G M_\star}{a^3}}, \quad v_K = \Omega_K \, a = \sqrt{\frac{G M_\star}{a}}$$

Circumstellar gas at temperature $T_{\mathrm{gas}}$, isothermal index $\gamma = 1.0$, and mean molecular weight $\mu = 2.34$ has isothermal sound speed and pressure scale height:

$$c_s = \sqrt{\frac{\gamma \, k_B \, T_{\mathrm{gas}}}{\mu \, m_p}}, \quad H_g = \frac{c_s}{\Omega_K}$$

Gas drag causes solid pebbles with dimensionless Stokes number $\mathrm{St}$ to settle toward the disk midplane against turbulent diffusion parameterized by $\alpha_{\mathrm{turb}}$ ([Youdin and Lithwick, 2007](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)):

$$H_{\mathrm{peb}} = H_g \sqrt{\frac{\alpha_{\mathrm{turb}}}{\alpha_{\mathrm{turb}} + \mathrm{St}}}$$

In the strongly coupled limit ($\mathrm{St} \ll \alpha_{\mathrm{turb}}$), pebbles stay well-mixed across the gas column ($H_{\mathrm{peb}} \to H_g$).
For decoupled pebbles ($\mathrm{St} \gg \alpha_{\mathrm{turb}}$), pebbles settle into a thin midplane layer ($H_{\mathrm{peb}} \ll H_g$).

The pebble surface density follows a radial power law relative to reference radius $a_0 = 1\text{ AU}$:

$$\Sigma_{\mathrm{peb}}(a) = \Sigma_{\mathrm{peb},0} \left(\frac{a}{a_0}\right)^{-p_{\mathrm{peb}}}$$

The corresponding midplane pebble volume density is $\rho_{\mathrm{peb}} = \Sigma_{\mathrm{peb}} / (\sqrt{2\pi} H_{\mathrm{peb}})$.

---

## Planetesimal Accretion Regimes

Planetesimals grow by capturing pebbles from the circumstellar disk or through mutual collisions in planetesimal swarms:

### 1. Pebble Accretion

Aerodynamic drag dissipates the kinetic energy of small particles ($\mathrm{St} \sim 10^{-3} - 1.0$) inside the gravitational sphere of influence of the planetesimal, causing pebbles to spiral onto the surface ([Ormel and Klahr, 2010](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Lambrechts and Johansen, 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).

The characteristic interaction lengths are the Bondi radius $R_B$ and Hill radius $R_H$:

$$R_B = \frac{G M}{c_s^2}, \quad R_H = a \left(\frac{M}{3 M_\star}\right)^{1/3}$$

The transition between the Bondi and Hill capture regimes occurs at the transition mass ([Lambrechts and Johansen, 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)):

$$M_{\mathrm{trans}} = \sqrt{\frac{1}{3}} \, \frac{v_{\mathrm{hw}}^3}{G \Omega_K}$$

where the sub-Keplerian gas headwind velocity is $v_{\mathrm{hw}} = \eta v_K \approx 1.5 (c_s / v_K)^2 v_K$.

#### Bondi Regime ($M < M_{\mathrm{trans}}$)

For small planetesimals, gas headwind sets the approach velocity.
The Bondi capture radius is bounded by the Hill sphere ([Ormel and Klahr, 2010](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)):

$$r_{\mathrm{acc},B} = \min\left(R_H, \, 2 \sqrt{\frac{\mathrm{St}}{\Omega_K} \frac{G M}{v_{\mathrm{hw}}}}\right)$$

The mass accretion rate follows either 2D sheet accretion or 3D spherical capture according to $r_{\mathrm{acc},B} \gtrless H_{\mathrm{peb}}$:

$$\dot{M}_{B,\mathrm{2D}} = 2 \, r_{\mathrm{acc},B} \, \Sigma_{\mathrm{peb}} \, v_{\mathrm{hw}}, \quad \dot{M}_{B,\mathrm{3D}} = \pi \, r_{\mathrm{acc},B}^2 \, \rho_{\mathrm{peb}} \, v_{\mathrm{hw}}$$

#### Hill Regime ($M \ge M_{\mathrm{trans}}$)

For larger bodies, stellar tidal shear governs the encounter velocity $v_H = \Omega_K R_H$, and the capture radius expands:

$$r_{\mathrm{acc},H} = R_H \, \mathrm{St}^{1/3}$$

The corresponding 2D and 3D accretion rates are:

$$\dot{M}_{H,\mathrm{2D}} = 2 \, r_{\mathrm{acc},H} \, \Sigma_{\mathrm{peb}} \, (\Omega_K R_H), \quad \dot{M}_{H,\mathrm{3D}} = \pi \, r_{\mathrm{acc},H}^2 \, \rho_{\mathrm{peb}} \, (\Omega_K R_H)$$

In `:pebble_auto` mode, the solver evaluates $M_{\mathrm{trans}}$ dynamically and switches between the Bondi and Hill formulations.

### 2. Safronov Gravitational Focusing

In gas-depleted disks or planetesimal swarms with surface density $\Sigma_{\mathrm{pl}}$ and velocity dispersion $\sigma_v$, gravitational focusing enhances the geometric cross-section ([Safronov, 1972](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)):

$$\Theta = \frac{v_{\mathrm{esc}}^2}{2 \sigma_v^2} = \frac{G M}{R \, \sigma_v^2}, \quad F_g = 1 + 2\Theta$$

$$\dot{M}_{\mathrm{saf}} = \pi \, R^2 \, \Sigma_{\mathrm{pl}} \, \Omega_K \, F_g$$

When $\sigma_v \gg v_{\mathrm{esc}}$, $\Theta \to 0$ and $F_g \to 1$ in the geometric limit.
When $\sigma_v \ll v_{\mathrm{esc}}$, $\Theta \gg 1$ and $F_g \approx 2\Theta$, producing runaway gravitational focusing.

### 3. Analytical Growth Modes

`Erebus.jl` also provides three analytical growth modes:
- **Constant mass rate (`:constant_rate`):** $\dot{M} = \dot{M}_0$.
- **Linear radius expansion (`:linear_radius`):** $\dot{R} = \dot{R}_0 \implies \dot{M} = 4\pi R^2 \rho_{\mathrm{bulk}} \dot{R}_0$.
- **Exponential growth (`:exponential`):** $\dot{M} = M / \tau_{\mathrm{growth}}$.

Accretion acts over the window overlap $[t, t + \Delta t] \cap [t_{\mathrm{start}}, t_{\mathrm{start}} + t_{\mathrm{duration}}]$, with `t_start_myr`, `t_duration_myr`, and `tau_growth_myr` converted by `time.yearlength`.
Step increments integrate analytically for `:constant_rate`, `:linear_radius`, and `:exponential`, and clamp mutually so neither $M$ nor $R$ exceeds $M_{\mathrm{target}}$ or $R_{\mathrm{target}}$.

**Where this is checked.** [Planetesimal Accretion Engine, Impact Heating, and Onion-Shell Structure](../reference/benchmarks/planetesimal_accretion.md).

---

## Expanding Boundary Mechanics on Marker Grids

`Erebus.jl` tracks the expanding planetesimal radius on a staggered Eulerian grid coupled with Lagrangian markers:

1. **Sticky-Air Representation:** Space around the body holds low-viscosity sticky-air markers (marker type `tm = 3`), while accreted crust markers take type `tm = 2`.
2. **Exact 3D Spherical Volume Mapping:** A mass increment $\Delta M$ expands the planetesimal radius by:
   $$\Delta R = \left( R^3 + \frac{3\,\Delta M}{4\pi\,\rho_{\mathrm{bulk}}} \right)^{1/3} - R$$
   This formula conserves 3D spherical volume $\Delta V = \Delta M / \rho_{\mathrm{bulk}}$ without first-order truncation error.
   All sticky-air markers inside $r \le R + \Delta R$ convert to solid crust markers.
   When domain telescoping is active (`telescoping.active = true`), the domain expands before the step snapshot whenever the projected post-step radius crosses `telescoping.r_threshold_fraction` of the half-domain width.
3. **Property Initialization:** Each converted marker receives:
   - the accreted shell porosity $\phi_{\mathrm{accreted}}$;
   - the bulk iron volume fraction $X_{\mathrm{fe,bulk}}$ and equilibrium molten metal fraction $X_{\mathrm{fe,m}}(T_{\mathrm{accreted}})$;
   - the volatile concentrations ($\mathrm{H}_2\mathrm{O}, \mathrm{C}, \mathrm{N}, \mathrm{S}$) and impact temperature $T_{\mathrm{accreted}}$;
   - the rock constitutive properties: viscosity, shear modulus, friction angle, cohesion, tensile strength, density, volumetric heat capacity, thermal conductivity, and thermal expansion coefficients.
4. **Accretion Epoch and Timestep Synchronization:** Converted markers store their accretion timestamp $t_{\mathrm{acc}} = \max(t, t_{\mathrm{start}})$.
   When adaptive hydromechanical or thermal timestepping reduces $\Delta t$ below the initial trial step duration, the accreted mass increment $\Delta M$, radius increment $\Delta R$, and shell marker conversion are synchronized with the converged timestep $\Delta t$.

---

## Impact Heating Thermodynamics

Projectiles strike the surface with specific kinetic energy:

$$u_{\mathrm{acc}} = \frac{G M}{R} + \frac{1}{2} v_\infty^2$$

A fraction $h_{\mathrm{impact}} \in [0, 1]$ is retained as internal heat, while the remainder radiates to space:

$$\Delta T_{\mathrm{impact}} = \frac{h_{\mathrm{impact}} \, u_{\mathrm{acc}}}{c_p}$$

$$T_{\mathrm{accreted}} = T_{\mathrm{ambient}} + \Delta T_{\mathrm{impact}}$$

Buried impact energy raises outer-layer temperatures during rapid embryo growth ([Sramek et al., 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).

**Where this is checked.** [Planetesimal Accretion Engine, Impact Heating, and Onion-Shell Structure](../reference/benchmarks/planetesimal_accretion.md).

---

## Disk Snowline Volatile Coupling

Disk temperature at heliocentric distance $a$ determines the volatile budget of newly accreted material:

- **Outside Water Snowline ($T_{\mathrm{disk}} \le 160\text{ K}$):** Converted markers receive hydrated rock ($XW = 0.40$) with $10\text{ wt\%}$ bulk $\mathrm{H}_2\mathrm{O}$, representing carbonaceous chondrite precursors.
- **Inside Water Snowline ($T_{\mathrm{disk}} > 160\text{ K}$):** Converted markers receive dry anhydrous rock ($XW = 0.0$, $0.1\text{ wt\% H}_2\mathrm{O}$), representing ordinary and enstatite chondrite precursors.

Accreted rock mineral hydration is governed by `accretion.XH2O_wet_wtpct` and `XH2O_dry_wtpct`, with hydration extent `XWsolid_wet` and `XWsolid_dry`.
When multi-species volatile mixtures are active (`volatile_mixture.active`), cryogenic ice condensation is tracked in dedicated `hcnspo` marker ice arrays (`X_ice_H2O_m`, `X_ice_CO2_m`) without inflating silicate mineral water content.

**Where this is checked.** [Planetesimal Accretion Engine, Impact Heating, and Onion-Shell Structure](../reference/benchmarks/planetesimal_accretion.md).

---

## Radiogenic Onion-Shell Thermal Structure

Short-lived $^{26}\mathrm{Al}$ decays with mean lifetime $\tau = 1.035\text{ Myr}$ ($t_{1/2} \approx 0.717\text{ Myr}$):

$$Q(t) = Q_0 \, e^{-t / \tau}$$

Early-accreted interior material ($t < 1\text{ Myr}$) experiences peak $^{26}\mathrm{Al}$ heating and can melt and segregate an iron core.
Outer shells accreted at later epochs ($t > 1.5\text{ Myr}$) inherit decayed $^{26}\mathrm{Al}$ inventories and remain cold, unmelted, and volatile-rich ([Merk et al., 2002](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).

**Where this is checked.** [Planetesimal Accretion Engine, Impact Heating, and Onion-Shell Structure](../reference/benchmarks/planetesimal_accretion.md).

---

## Multi-Stage Accretion Transitions: Onset and Isolation Mass

In protoplanetary disks, growth from small planetesimals to planetary embryos spans three regimes separated by aerodynamic onset mass $M_{\mathrm{onset}}$ and pebble isolation mass $M_{\mathrm{iso}}$.
Unlike $M_{\mathrm{trans}}$, which separates Bondi and Hill pebble capture, $M_{\mathrm{onset}}$ separates collisional growth from pebble accretion.

### 1. Sub-Keplerian Gas Headwind
Gas pressure support reduces the azimuthal velocity of disk gas below the circular Keplerian velocity $v_K = \sqrt{G M_\star / a}$:

$$v_{\mathrm{gas}} = v_K (1 - \eta)$$

$$\eta = -\frac{1}{2} \left(\frac{c_s}{v_K}\right)^2 \frac{\partial \ln P}{\partial \ln r} \approx 1.5 \left(\frac{c_s}{v_K}\right)^2$$

Keplerian solid bodies encounter this sub-Keplerian gas as a continuous headwind with relative velocity:

$$v_{\mathrm{hw}} = \eta v_K = 1.5 \frac{c_s^2}{v_K}$$

### 2. Pebble Accretion Onset Mass ($M_{\mathrm{onset}}$)
Pebble accretion operates in the settling regime when a pebble entering the gravitational capture radius settles onto the planetesimal within one stopping time $t_s = \mathrm{St} / \Omega_K$, rather than being swept past by the headwind.
Equating the headwind Bondi radius $R_{B,\mathrm{hw}} = G M / v_{\mathrm{hw}}^2$ to the drift deflection distance $v_{\mathrm{hw}} t_s$ yields the settling onset threshold ([Visser and Ormel, 2016](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)):

$$M_{\mathrm{onset}} = f_{\mathrm{onset}} \frac{v_{\mathrm{hw}}^3 \, \mathrm{St}}{G \Omega_K}$$

where $f_{\mathrm{onset}} = 1.0$ is the hydrodynamic calibration factor, $\mathrm{St}$ is the dimensionless Stokes number, and $\Omega_K = \sqrt{G M_\star / a^3}$ is the orbital frequency.
For $M < M_{\mathrm{onset}}$, gravity is insufficient to overcome gas drag, and accretion proceeds via pairwise planetesimal collisions ([Safronov, 1972](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).

### 3. Pebble Isolation Mass ($M_{\mathrm{iso}}$)
When the growing protoplanet perturbs the surrounding gas disk, spiral density waves carve a partial gap, creating an exterior pressure bump where $\partial P / \partial r > 0$.
Inward-drifting pebbles become trapped at this pressure maximum, cutting off further pebble accretion onto the central embryo ([Lambrechts et al., 2014](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Bitsch et al., 2018](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)):

$$M_{\mathrm{iso}} = f_{\mathrm{iso}} M_\star \left(\frac{H_g}{a}\right)^3 = f_{\mathrm{iso}} M_\star \left(\frac{c_s}{v_K}\right)^3$$

where $H_g = c_s / \Omega_K$ is the disk scale height, $M_\star$ is stellar mass, and $f_{\mathrm{iso}} = 0.5$ sets the default isolation prefactor.
Beyond $M_{\mathrm{iso}}$, planet growth transitions to embryo collisions modeled with `stage3_mode`.

### Configuration Controls for Multi-Stage Growth

To activate dynamic multi-stage accretion transitions ($M_{\text{onset}}$ and $M_{\text{iso}}$), set `mode = "multistage"` in `[accretion]`:

```toml
[accretion]
active               = true
mode                 = "multistage"
stage1_mode          = "safronov"
stage2_mode          = "pebble_hill"
stage3_mode          = "safronov"
transition_smoothing = true
transition_width     = 0.1
```

In TOML files, write mode names as strings without the leading colon (`"pebble_hill"`, `"multistage"`).
Each `stage1_mode`, `stage2_mode`, and `stage3_mode` must be one of `constant_rate`, `linear_radius`, `exponential`, `safronov`, `pebble_bondi`, `pebble_hill`, or `pebble_auto`, and `transition_width` must lie in $[0, 0.5]$, or configuration validation throws `ArgumentError`.
In single-regime modes (`"pebble_hill"` or `"pebble_auto"`), $M_{\mathrm{onset}}$ and $M_{\mathrm{iso}}$ thresholds are not evaluated.

**Where this is checked.** [Multi-Stage Planetesimal Accretion Sequence](../reference/benchmarks/multistage_accretion.md).
