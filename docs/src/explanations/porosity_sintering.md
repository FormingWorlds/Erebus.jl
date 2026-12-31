# Porosity: Cold Pressing and Hot Sintering

A young planetesimal accretes from loose dust with high porosity, the volume fraction of empty pores.
Porous rock conducts heat poorly, so an outer porous shell insulates the deep interior.
The optional dry porosity module of `Erebus.jl` tracks dry porosity $\phi_d$ (dimensionless) on each rock marker.
Two irreversible processes lower $\phi_d$: cold pressing under overburden weight and hot sintering above 700 K ([Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering); [Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)).
Dry porosity scales rock density, volumetric heat capacity, radiogenic heating, and thermal conductivity.
The module can run together with silicate melting, metallic core formation, and $^{60}\mathrm{Fe}$ decay ([Configuration Schema](../reference/config_schema.md#porosity)).

---

## Default `model = "none"` versus dry porosity

With `porosity.model = "none"` (default), the dry porosity module allocates no extra marker arrays, draws no random numbers, and uses fluid-saturated poroelasticity ([Governing Equations](governing_equations.md)).
Setting `porosity.model = "henke2012"` adds four fields per rock marker: current dry porosity $\phi_d$, pre-sintering cold-pressed porosity $\phi_0$, peak temperature in K, and cumulative sintered porosity loss.

Under `henke2012`, rock pores hold no liquid water.
Grid water porosity stays pinned at `poroelasticity.phimin` ($10^{-4}$ by default).
Darcy fluid advection and compaction shear heating vanish, and adaptive time steps follow solid marker speed (`time.dxymax`) rather than fluid speed.
In `telemetry.csv`, `phi_max` and `phi_mean` report dry rock marker porosity $\phi_d$ (including crust markers, or 0 when no rock markers exist).

!!! details "Water-porosity floor bounds and decoupled fluid fields"
    Configuration validation requires `0 < poroelasticity.phimin <= 1e-3` (`1e-3`) so the solid factor $1 - \phi$ in adiabatic heating stays within 0.1 % of 1.
    Fluid pressure advects passively with solid markers without entering outer thermomechanical convergence, Anderson mixing weights, or `time.dxymax_fluid`.

---

## Processes compatible with the dry porosity model

Silicate melting (`melting.active`), iron core formation (`coreformation.percolation_active` or `coreformation.settling_active`), and $^{60}\mathrm{Fe}$ heating (`thermodynamics.hr_fe`) can run alongside `henke2012`.
Because dry pores contain no aqueous fluid or gas phase, `validate_config` rejects `henke2012` when any hydrous, volatile, or domain-growth module is enabled:
- Hydration reactions, surface venting, subgrid hydrothermal convection, accretion, or domain telescoping.
- Melt volatiles, pyrolysis kinetics, two-phase magma transport, magma degassing, or metal-silicate volatile partitioning.
- Normative phase tracking (`phase_tracking`), multi-snowline ices (`volatile_mixture`), redox buffers (`redox`, which couple metal to gas species), or tensile hydrofracture (`poroelasticity.hydrofracture`, which requires pore-water pressure).

Initial rock composition must also be anhydrous (`materials.XWsolidm_init = [0.0, 0.0, nan]`).

!!! details "Ordering constraints with metallic core formation and $^{60}\mathrm{Fe}$"
    When core formation is active, `porosity.T_sinter` (700 K default) and initial rock temperatures `materials.tkm0[1:2]` must lie below `coreformation.T_eutectic` (`ArgumentError` otherwise).
    Interior rock under pressure therefore sinters before iron melts; markers reaching `T_eutectic` with $\phi_d \ge 10^{-3}$ hold metal immobile until $\phi_d < 10^{-3}$.
    When `thermodynamics.hr_fe = true`, `coreformation.Xfe_bulk` must lie in $[0, 1]$ with positive finite `coreformation.rho_metal`.

---

## Dry rock in the Stokes-Darcy solve

Every cell center in rock and sticky air is treated as dry under `henke2012`, decoupling solid deformation from pore-water parameters.
A dry cell sets Biot-Willis coupling to zero, equates fluid pressure to total pressure ($P_f = P_t$), and zeroes Darcy face fluxes.
Solid continuity then reduces to single-phase elastic compressibility $\beta_s$ (`poroelasticity.betasolid`, in $\text{Pa}^{-1}$, set to zero on step 1):

$$\nabla \cdot \mathbf{v}_s + \beta_s \frac{P_t - P_t^{0}}{\Delta t} = 0$$

Here $\mathbf{v}_s$ is solid velocity in m/s, $P_t^{0}$ is previous-step total pressure in Pa, and $\Delta t$ is the time step in s.
Varying rock permeability `materials.kphim0` over twelve orders of magnitude or fluid compressibility `poroelasticity.betafluid` from $0$ to $10^{-5}\;\text{Pa}^{-1}$ changes solid velocity, temperature, and $\phi_d$ by less than `1e-10` in a 4-step 200 km run.
A forced checkpoint restart with modified `phimin` or `kphim0` reproduces the velocity, step, and $\phi_d$ of the checkpoint values to `1e-10`.

!!! details "Darcy resistance overflow check and solver restrictions"
    Markers still evaluate $\eta_f / k(\phi_{\min})$ (up to $10^{12}\;\text{Pa}\cdot\text{s}$ over $8.0 \times 10^{-24}\;\text{m}^2$ for default mantle), so `validate_config` rejects non-positive `kphim0` or `phimin`/`kphim0` pairs whose Darcy resistance overflows `Float64`.
    `validate_config` also rejects `solver.hydromech_solver = "matrix_free"` (which lacks dry-cell equations) and `"iterative"` (untested with dry cells) under `henke2012`.

---

## Cold pressing under overburden pressure

Overlying rock weight packs cold dust grains closer together.
Unsintered porosity decreases irreversibly as peak confining pressure increases ([Güttler et al., 2009](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering); [Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering), Eq. 15; [Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering), Eq. 10):

$$\phi_H(P) = 0.42 + \frac{0.46}{(P / P_0)^{1.72} + 1}, \qquad \phi_0 = \min\!\left(\phi_\mathrm{init},\,\phi_H(P),\,\phi_\mathrm{cap}\right)$$

Here $P$ is confining pressure converted from Pa to bar ($10^{-5}\;\text{bar/Pa}$), $P_0 = 0.13\;\text{bar}$, $\phi_\mathrm{init}$ is initial porosity (`porosity.phi_init`), and $\phi_\mathrm{cap} = 0.85$ (`porosity.phi_cap`, matching `i2elvis`).
The pressing curve gives $\phi_H = 0.88$ at $P = 0$, $\phi_H = 0.65$ at $P = P_0$, and $\phi_H = 0.4286012$ at $10 P_0 = 1.3\;\text{bar}$, approaching the dense random packing limit of 0.42.

Before sintering begins, each step updates $\phi_0 \leftarrow \min(\phi_0, \phi_0(P))$ and $\phi_d \leftarrow \min(\phi_d, \phi_0)$ so unloading never re-opens pores.
Once cumulative sintered porosity loss reaches $10^{-12}$, $\phi_0$ freezes permanently at its pre-sintering value ([Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering), Eq. 37), whereas `i2elvis` recomputes $\phi_0(P)$ every step.

!!! details "Rounding threshold and newly added markers"
    A sintering drop below `1e-12` does not freeze $\phi_0$, so later cold pressing can still lower $\phi_0$.
    Markers added mid-run with $\phi_d$ already below $\phi_0$ keep that lower $\phi_d$, so $\phi_0 - \phi_d$ can exceed cumulative sintering loss on those markers.

---

## Hot sintering kinetics and grain geometry

### Grain Contact Geometry and Amplified Stress

Above $T_\mathrm{sinter} = 700\;\text{K}$ (`porosity.T_sinter`), creep flattens point contacts among 8-coordinated spherical grains of initial radius $R_0$ (`porosity.grain_radius` $= 10^{-6}\;\text{m}$).
Circular contact faces of radius $a$ in m grow while grain radius $R$ in m expands at constant solid volume ([Kakar and Chaklader, 1967](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering); [Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering), Eqs. 34 to 41):

$$R^3 - 3 R^2 R_0 X^{1/3} + R_0^3 X + R_0^3 = 0, \qquad \sigma = \frac{2\sqrt{3}\,(R^2 - a^2)\,P}{\pi a^2}$$

Here $X = (1 - \phi_0)/(1 - \phi)$ is the dimensionless relative-density ratio, $a^2 = R^2 - R_0^2 X^{2/3}$, and $\sigma$ is the amplified contact stress in bar.
Safeguarded Newton-bisection solves for $R \in [R_0, 2 R_0 X^{1/3}]$ (`a = 0` at $X = 1$).
For $X \le 1/3$ (which occurs only when $\phi_0 \ge 2/3$ and $\phi_d \le 3\phi_0 - 2$), contact faces overlap and `Erebus.jl` holds $X = 1/3 + 10^{-12}$.

### Power-Law Olivine Creep Rate

Contact stress drives power-law dislocation creep of olivine grains ([Schwenn and Goetze, 1978](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering); [Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)):

$$\frac{\mathrm{d}\phi}{\mathrm{d}t} = -F(\phi)\,A\,(1 - \phi)\,\frac{\sigma^{n}}{(100\,R)^3}\,\exp\!\left(-\frac{E_\mathrm{act}}{R_\mathrm{gas} T}\right)$$

Here $A = 4 \times 10^{-5}\;\text{cm}^3\,\text{bar}^{-n}\,\text{s}^{-1}$, stress exponent $n = 1.5$, activation energy $E_\mathrm{act} = 85000\;\text{cal/mol}$, and gas constant $R_\mathrm{gas} = 1.9872\;\text{cal/(K}\cdot\text{mol)}$.
Factor $100\,R$ converts grain radius from m to cm, and pinch-off factor $F(\phi) = \min(1, 10\phi)$ slows final pore closure below $\phi = 0.1$.
Because the rate scales as $R^{-3}$, chondrite matrix grains of 0.1 to 0.2 $\mu\text{m}$ ([Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)) sinter roughly $10^2$ to $10^3$ times faster than the $1\;\mu\text{m}$ default.

!!! details "Literature sign corrections"
    Printed Eq. 44 of [Henke et al. (2012)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) writes $+E_\mathrm{act}/(T R_\mathrm{gas})$ and printed Eq. 13 of [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) omits the leading minus sign.
    Both `Erebus.jl` and `i2elvis` evaluate the negative Arrhenius exponent and negative $\mathrm{d}\phi/\mathrm{d}t$ above.

---

## Adaptive backward-Euler time integration

Contact radius $a = 0$ makes the creep rate singular at sintering onset.
The solver limits the porosity drop per substep to `dphi_max` (default 0.01, minimum $10^{-12}$) until it reaches the substep limit.
The last allowed substep uses all remaining time and can exceed this drop.
For a substep of length $h$ in seconds, `sinter_porosity_step` uses backward Euler.
The second expression gives the approximate drop at the onset of sintering.

$$\phi^{k+1} = \phi^{k} - h\,r(\phi^{k+1}), \qquad \Delta\phi(t) \approx \left[(n + 1)K\,t\right]^{1/(n+1)}$$

Here $r(\phi) = |\mathrm{d}\phi/\mathrm{d}t|$ is the sintering rate magnitude in $\text{s}^{-1}$, $t$ is elapsed sintering time in s, and $K$ (in $\text{s}^{-1}$) is the asymptotic onset prefactor at $\phi_0$.
Each substep bisects $\phi^{k+1} \in (0, \phi^k]$ to adjacent `Float64` endpoints, capped at 1000 substeps per marker and time step (the final substep takes any remaining time, and the log reports markers hitting the cap).
The step returns $\phi$ unchanged when $P = 0$, $\phi = 0$, or $\Delta t = 0$.

!!! details "Derivation of the onset law and substep motivation"
    Expanding the grain cubic for small $\epsilon = 1 - X \approx \Delta\phi/(1 - \phi_0)$ with $R = R_0(1 + \delta)$ gives $\delta = \epsilon^2/9$, $a^2 \approx \tfrac{2}{3}R_0^2\epsilon$, and $\sigma \approx 3\sqrt{3}(1 - \phi_0)P/(\pi\Delta\phi)$.
    Substituting into the creep law gives $\mathrm{d}\Delta\phi/\mathrm{d}t = K\,\Delta\phi^{-n}$ with $K = F(\phi_0)A(1 - \phi_0)[3\sqrt{3}(1 - \phi_0)P/\pi]^n (100 R_0)^{-3}\exp(-E_\mathrm{act}/(R_\mathrm{gas}T))$.
    Integrating from $\Delta\phi = 0$ gives $\Delta\phi \propto t^{2/5}$ for $n = 1.5$; a single unsplit backward-Euler step solves $\Delta\phi^{n+1} = K t$ and captures only $(2/5)^{2/5} \approx 0.69$ of the exact drop.

---

## Bulk density, heat capacity, and porous conductivity

Empty pore space lowers bulk rock density $\rho = \rho_s(1 - \phi_d)$, volumetric heat capacity $\rho c_p = (\rho c_p)_s(1 - \phi_d)$, and radiogenic power $H = H_s(1 - \phi_d)$ linearly ([Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering), Eq. 11).
Porous thermal conductivity $k_\mathrm{por}$ in $\text{W/(m}\cdot\text{K)}$ follows the 3-branch piecewise join of [Lichtenberg et al. (2016a, Eq. 12)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) to the two powder and meteorite fits of [Henke et al. (2012, Eqs. 28 and 29)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering), floored at $10^{-3}\;\text{W/(m}\cdot\text{K)}$:

$$k_\mathrm{por} = \begin{cases} k_1 & \phi_d < 0.2 \\ \left(k_1^4 + k_2^4\right)^{1/4} & 0.2 \le \phi_d \le 0.4 \\ k_2 & \phi_d > 0.4 \end{cases}, \qquad k_1 = k\,e^{-\phi_d/0.08}, \quad k_2 = k\,e^{-1.2 - \phi_d/0.167}$$

Here $k$ is dense solid conductivity in $\text{W/(m}\cdot\text{K)}$.
Unlike the single smooth function of [Henke et al. (2012, Eq. 30)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering), this 3-branch form (and the $-1.2$ sign, matching `i2elvis`) jumps by about 26 % at $\phi_d = 0.2$ and slightly at $\phi_d = 0.4$.
The same $k_\mathrm{por}$ applies in marker-to-grid mapping, subgrid thermal diffusion, and radiative surface faces.

---

## Rock That Holds Metal

Chondritic rock holds grains of iron metal between its silicate grains.
The metal makes the rock heavier and a better conductor, it carries the $^{60}\mathrm{Fe}$, and later it forms the core.

### One share for all properties

The parameter `coreformation.Xfe_bulk` is the metal share $x$: the volume of metal over the volume of metal and dry silicate.
The pores are not part of this share, so a rock keeps its amount of metal when its pores close.
With the porosity $\phi$ (water, ice or dry pores), dry rock holds the volume shares

$$f_\mathrm{sil} = (1 - \phi)(1 - x), \qquad f_\mathrm{met} = (1 - \phi)\,x, \qquad f_\mathrm{pore} = \phi$$

Silicate that binds water swells, but the metal does not.
Hydrated rock therefore holds a smaller share $m$ of metal in its solid than dry rock:

$$m = \frac{x}{x + (1 - x)\left[1 + X_W\left(V_W^s / V_D^s - 1\right)\right]}$$

Here $X_W$ is the molar fraction of hydrated silicate, and $V_D^s$ and $V_W^s$ are the molar volumes of dry and hydrated silicate in m$^3$/mol.
Only the silicate binds water.
Each marker stores its amount of silicate in mol and its volume of metal in m$^3$, and both stay the same while water flows, reacts or freezes.

### Weight, heat capacity and decay heat

The density of the solid is the mean of its $2$ parts by volume, and the density of the rock adds the pores:

$$\rho = (1 - \phi)\left[(1 - m)\,\rho_\mathrm{sil} + m\,\rho_\mathrm{met}\right] + \phi\,\rho_\mathrm{f}$$

Here $\rho_\mathrm{sil}$, $\rho_\mathrm{met}$ and $\rho_\mathrm{f}$ are the densities of silicate, metal and pore water in kg/m$^3$; dry pores have $\rho_\mathrm{f} = 0$.
The heat capacity per volume follows the same rule, and it includes the heat of fusion of silicate and metal.
The decay heat of $^{26}\mathrm{Al}$ belongs to the silicate and that of $^{60}\mathrm{Fe}$ to the metal.

### Conductivity

Heat that flows through rock crosses silicate and metal in turn, so the metal helps less than its share suggests.
The model takes the rule of Bruggeman for a random mixture, which [Henke et al. (2016)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) and [Gail and Trieloff (2018)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) use for chondrites.
The conductivity $k_s$ of the solid is the positive root of

$$(1 - m)\,\frac{k_\mathrm{sil} - k_s}{k_\mathrm{sil} + 2 k_s} + m\,\frac{k_\mathrm{met} - k_s}{k_\mathrm{met} + 2 k_s} = 0$$

Here $k_\mathrm{sil}$ and $k_\mathrm{met}$ are the conductivities of silicate and metal in W/(m K).
The pores come second: $k_s$ takes the place of $k$ in the rule for dry pores above, or of the solid in the rule for pores with water.
The factors for convection in the pore water and in molten silicate then multiply the conductivity of this whole rock.
With $k_\mathrm{sil} = 3$ and $k_\mathrm{met} = 30\;\text{W/(m}\cdot\text{K)}$, rock with $20$ percent of metal conducts $5.04\;\text{W/(m}\cdot\text{K)}$.
Parallel plates of metal would give $8.40\;\text{W/(m}\cdot\text{K)}$, which is more than a random mixture can reach ($7.02\;\text{W/(m}\cdot\text{K)}$).

### Metal that moves

Liquid metal and solid silicate change places in equal volumes of dry solid.
Each marker therefore keeps the volume of its dry solid, and the body keeps its metal, its silicate and its bound water.
Silicate that moves takes its bound water with it.
Metal stays in place while the dry porosity $\phi_d$ is $10^{-3}$ or more ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation), Sect. 2.2).

!!! details "Worked example with dry pores"
    At 300 K with $\phi_d = 0.50$, $x = 0.20$, $\rho_\mathrm{sil} = 3300$, $\rho_\mathrm{met} = 5700\;\text{kg/m}^3$, $k_\mathrm{sil} = 3.0$, and $k_\mathrm{met} = 30.0\;\text{W/(m}\cdot\text{K)}$, the solid has $3780\;\text{kg/m}^3$ and the rock $1890\;\text{kg/m}^3$.
    The solid conducts $5.04\;\text{W/(m}\cdot\text{K)}$ and the porous rock $0.0760\;\text{W/(m}\cdot\text{K)}$.

!!! details "Files of runs with metal"
    A checkpoint holds the volume of metal of each marker (`v_metal_m`).
    A file without this field loads only if its rock has no metal; else the load stops with a `CheckpointError`, because the amount of metal is not known.
    A forced restart that switches metal on for a file without metal gives each marker the share `Xfe_bulk` at the same volume of solid, and the water sums start again.

**Known limit.** `coreformation.k_metal` is a constant, $30\;\text{W/(m}\cdot\text{K)}$ by default.
[Gail and Trieloff (2018)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) (their Fig. 3) show how the conductivity of iron with $8$ mole percent of nickel changes with temperature, from the tables of [Ho et al. (1978)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering).
It is $26$ at 200 K, $30.5$ at 300 K, $34$ at 600 K and $24\;\text{W/(m}\cdot\text{K)}$ at 1100 K.
The constant therefore differs from this curve by at most $25$ percent between 200 K and 1100 K, and rock with $20$ percent of metal by at most $5$ percent.
Below 200 K the metal conducts less, for example about $19\;\text{W/(m}\cdot\text{K)}$ at 100 K.
The curve does not cover liquid metal with sulfur.

**Where this is checked.** [Rock With Metal](../validation/rock_with_metal.md), `test/test_porosity_henke.jl` and [Core Formation](../validation/core_formation.md).

---

## Hydrostatic setup and Stokes marker pressure

Before the first Stokes solve, initialization integrates $\mathrm{d}P/\mathrm{d}r = -\rho(r)g(r)$ inward from $P(R_p) = 0$ to a fixed point with $\rho(r) = \rho_s[1 - \phi_0(P)]$.
Under `:enclosed_mass`, spherical gravity is $g = GM(r)/r^2$, where $M(r)$ is enclosed sphere mass in kg and $G = 6.674 \times 10^{-11}\;\text{m}^3\,\text{kg}^{-1}\,\text{s}^{-2}$.
Under `:poisson2d` ($\nabla^2\Phi = (8/3)\pi G\rho$, with gravitational potential $\Phi$ in J/kg), cylindrical gravity is $g = (8/3)\pi G\,m(r)/r$, where $m(r) = \int_0^r \rho(r')r'\,\mathrm{d}r'$ in kg/m ($2\pi m(r)$ is cylinder mass per unit length).
Both modes give central pressure $(2/3)\pi G\rho^2 R_p^2$ at uniform density and match the step-1 Stokes center pressure to 5 %.

On subsequent steps, cold pressing, sintering, and Drucker-Prager plastic yield stress use interpolated Stokes total pressure minus `geometry.psurface`, clamped non-negative.
Silicate melting instead uses the absolute interpolated total pressure (`psurface + P` at setup, then Stokes $P_t$ from step 2 onward).

---

## Model simplifications and grid resolution limits

### Fixed-Radius Compaction and Known Limits

`Erebus.jl` holds dense dry silicate density at $3300\;\text{kg/m}^3$, differing from the $3500\;\text{kg/m}^3$ of [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) and omitting the temperature and pressure density terms of `i2elvis`.
As in [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) and `i2elvis`, outer radius $R_p$ stays fixed as $\phi_d$ drops, rather than shrinking shells by about 20 % ([Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering), Sect. 7.2.2).
Sintering at fixed radius raises integrated rock mass (by 37 % in 3-D and 46 % in 2-D in a 6-step 50 km run at 900 K, scaling central pressure as density ratio $f^2$ at fixed $R_p$ versus $f^{4/3}$ in 3-D or $f$ in 2-D at fixed mass), while keeping radiogenic $\mathrm{d}T/\mathrm{d}t$ invariant.
The markers keep their stored volume of metal, which is that of the rock without dry pores.
The metal mass that Erebus reports follows the density of the rock, so it rises with the rock mass while the pores close.

!!! details "Adiabatic factor, omitted compaction work, melting retention, and boundary conductivity"
    - Adiabatic heating uses grid water porosity `phimin` rather than $\phi_d$ (giving 1.72 times the $(1 - \phi_d)$-weighted value where $1 - \phi_d = 0.58$ at the center of a 50 km body).
    - The energy equation omits compressional work and gravitational shrinkage heat ([Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering), Eqs. 20 to 23).
    - Dry porosity does not reset on silicate melting, and sintering pauses during steps that skip the Stokes solve.
    - Radiative surface boundary faces evaluate $k_\mathrm{por}$ at unpressed $\phi_0(0) = \min(\phi_\mathrm{init}, 0.88, \phi_\mathrm{cap})$ and initial `coreformation.Xfe_bulk`.

### Near-Surface Grid Resolution Requirement

Grid pressure interpolation averages interior and sticky-air nodes over cell width $\Delta x$ in m.
Resolving the unpressed outer layer where $P < P_0 = 0.13\;\text{bar}$ ($1.3 \times 10^4\;\text{Pa}$) requires:

$$\Delta x < \frac{P_0}{\rho\,g}$$

At $\phi_\mathrm{init} = 0.75$ ($\rho = 825\;\text{kg/m}^3$) under `:enclosed_mass` gravity, $P$ reaches $P_0$ at 1667 m depth for $R_p = 20\;\text{km}$ and 564 m depth for $R_p = 50\;\text{km}$ (unresolved on $17 \times 17$ test grids where $\Delta x = 8.75\;\text{km}$).

---

## Measuring the unsintered porous shell depth

Where does the outer porous shell end after radiogenic heating subsides?
In the 1-D reference model ($\phi_\mathrm{init} = 0.25$, 2 kyr steps), porous rock conducts only $0.21\;\text{W/(m}\cdot\text{K)}$ versus $3\;\text{W/(m}\cdot\text{K)}$ when compact, so a $20\;\text{km}$ body keeps a porous shell of `380 m` when formed at 1.5 Myr and `4.55 km` when formed at 2.5 Myr.
Function [`porous_shell_depth`](../reference/api_simulation.md) divides rock markers inside $R_p$ into 16 angular sectors and half-cell radial bins, finding the first bin per sector whose median marker sintered by at least $10^{-3}$ (or `phi_d <= 0.4` for `measure = :phi_gt_04`; empty bins are skipped, unsintered sectors return $R_p$, and `model = "none"` throws `ArgumentError`):

```julia
using Erebus
st = simulation_loop(cfg; output_path=mktempdir())
shell = porous_shell_depth(st, GridCoordinates(cfg.grid), cfg.geometry)
shell.median, shell.q25, shell.q75   # depths in m
```

---

## Verification and unit tests

Full-loop spherical porous-shell benchmarks and the complete unit-test inventory appear in [Porous Shell](../validation/porous_shell.md#Unit-checks-of-the-dry-porosity-laws), while constitutive, Stokes-decoupling, and restart assertions run in `test/test_porosity_henke.jl`.

!!! details "Key pinned unit-test and cross-code replay tolerances (`test/test_porosity_henke.jl`)"
    - **Constitutive & substep checks:** The grain radius agrees with the `BigFloat` root and the solid volume with its initial value to `1e-12`.
      For a porosity drop of $10^{-5}$, the relative deviation of the onset law from quadrature must be below `1.0e-4`.
      For a drop of $10^{-3}$, it must be below `1.0e-2`.
      The tests require an overflow error within 5 s and reject `dphi_max < 1e-12`.
      The single-step comparison with `i2elvis` (`tools/replay_i2elvis_porosity.jl`) uses 8 marker states and a relative tolerance of `1e-6`.
    - **Coupled Stokes & restart checks:** `phimin <= 1e-3` domain check; 200 km 4-step time step not below the one of `model = "none"` and less than a `factor 4` above it, with shear heating `< 1e-6 W/m^3`, water-parameter invariance `< 1e-10`, `pfm0` total-pressure tracking `< 1e-6`, and bitwise checkpoint-restart parity.
    - **Command:** `julia --project -t 2 -e 'using Test; include("test/test_porosity_henke.jl")'`
