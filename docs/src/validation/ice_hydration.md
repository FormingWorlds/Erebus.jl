# Ice, Hydration, and Dehydration

## What this page checks

This page checks how `Erebus.jl` melts pore ice, hydrates dry silicate into serpentine, and dehydrates serpentine back to dry rock.
Validation here means that we run `Erebus.jl` on cases with an independent calculation or a standalone model, and check that the two agree.
Every continuous integration (CI) run executes `Erebus.jl` in Cases 1, 3, 4, 5, 6, 8, and 9, plus a live `Nx = 25` water-limited run in Case 2.
Case 2 also checks the recorded `Nx = 65` and `Nx = 129` runs, while Case 7 and one Case 3 control use 1-D alone.
Without these checks, a run could react frozen ice below $273$ K, inflate hydrated $^{26}$Al heating by $46$ percent, or skip the $273$ K and $773$ K plateaus.

### The physics in brief

Planetesimals formed beyond the snowline accrete dry olivine-rich grains mixed with solid water ice in pores ([Grimm and McSween, 1989](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
Decay of short-lived $^{26}$Al (initial ratio $^{26}\text{Al}/^{27}\text{Al} = 5.0 \times 10^{-5}$) warms the frozen body from $170$ K to the ice melting point $T_{melt} = 273$ K.
Melting pore ice absorbs latent heat $L_f = 3.3355 \times 10^5$ J/kg and holds temperature on a plateau over $[T_{melt}, T_{melt} + \Delta T_{ice}]$ ($\Delta T_{ice} = 6.0$ K here).
Above $T_{melt} + \Delta T_{ice}$, liquid water reacts exothermically with dry silicate to form serpentine ([Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)), calibrated here to $\Delta H_{WD} = 57552$ J/mol of $\text{H}_2\text{O}$.
Continued $^{26}$Al decay later warms the core to the pressure-dependent serpentine breakdown boundary ([Ulmer and Trommsdorff, 1995](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)), calibrated here to $T_{eq}(P_f) \approx 773$ K at pore pressure $P_f$ in Pa ([Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
Endothermic dehydration absorbs $\Delta H_{WD}$ per mole of released water and buffers the core near $773$ K before dry rock warms further.
The case of the heated rock body with vents takes the default reaction values of the code instead, which give $T_{eq}(0) = (40000\;\text{J/mol})/(60\;\text{J/(mol K)}) \approx 667$ K without pore pressure.
At this temperature half of the rock is hydrated in equilibrium; the breakdown starts some K below it and ends some K above it.

### How the page is laid out

The page presents 9 validation cases, the shared model limits, and the full CI record:

- Thermal plateaus and reaction shells in a $50$ km planetesimal, against a 1-D model (`Nx = 65` CI case).
- A finer grid (`Nx = 129`) and water-limited alteration (`ice_hydration_suite` record).
- Runs with one wrong setting.
- Parcel and short-step checks: $273$ K plateau, reaction kinetics, hydration jump, $773$ K plateau, and cycle balance.
- Constitutive parity and literal guards of the 1-D model.
- The water budget of a heated rock body with vents.
- The 1-D model over planetesimal radius and formation time (4-by-4 table).
- A melting front, and the heat balance of rock with pore ice.
- Drying rock in closed pores, and ice that the vents leave.
- What the model leaves out.
- All recorded values.

## Terms on this page

- Pore fraction $\phi$, dimensionless: the volume fraction of rock occupied by ice or liquid water (`porosity.model = :none` turns off sintering, and the low permeability of the 50 km runs leaves reactions as the main change of $\phi$).
- Serpentine and wet silicate fraction $X_W$, dimensionless: serpentine is the hydrous silicate product, and $X_W$ is its molar fraction in the solid ($0$ dry, $1$ pure serpentine).
- Stoichiometric porosity $\phi_{stoich}$, dimensionless: the initial pore fraction `0.331288` where $1$ mole of $\text{H}_2\text{O}$ matches $1$ mole of dry silicate ($V_{\text{H}_2\text{O}} / (V_D^s + V_{\text{H}_2\text{O}})$).
- Anhydrous silicate volume ratio $f_{D,vol}(X_W)$, dimensionless: the ratio $V_D^s / ((1 - X_W) V_D^s + X_W V_W^s)$ (`0.68504` at $X_W = 1$) that scales $^{26}$Al power ([Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
- Parcel volume ratio $RV$, dimensionless: the ratio $\rho_{bulk,1} / \rho_{bulk,0}$ of reacted to step-start bulk density (`1.02371` when $\phi_0 = 0.35$ hydrates).
- Pore fluid pressure $P_f$, in Pa: the pore water pressure that shifts $T_{eq}(P_f)$ with slope $\Delta V_{WD} / \Delta S_{WD}$.
- Univariant versus solid-solution mode: `:univariant` concentrates breakdown inside $\Delta T_{dehyd} = 10$ K around $T_{eq}(P_f)$, whereas `:solid_solution` spreads breakdown across several hundred K ([Gerya, 2019](../reference/bibliography.md#Primary-References)).
- Picard passes, $\text{DHP}$ in W/m$^3$, $C_{rxn}$ in J/(m$^3$ K), and $C_{ice}$ in J/(m$^3$ K): fixed-point iterations repeat each thermal solve using reaction heat rate $\text{DHP}$, reaction damping $C_{rxn}$, and ice slope capacity $C_{ice} = \phi \rho_{ice} L_f / \Delta T_{ice}$.
- Marker, pressure node (P-node), and radial bin: rock particles carry composition on the 2-D Stokes-Darcy grid (solid viscosity $\eta_{solid}$ in Pa s), P-nodes sit at cell centres, and bins of width $\Delta x / 2$ group markers by radius $r$.
- Lagrangian spherical shell: a concentric 1-D shell of fixed dry-silicate mass whose volume updates as $V_i \leftarrow V_i / RV_i$.
- Calcium-aluminium-rich inclusions (CAIs): the refractory Solar System solids that define $t = 0$ for $^{26}$Al decay.
- Telemetry and plateau windows: `telemetry.csv` logs the domain peak temperature $T_{peak}(t)$ at every step; steps count on the $273$ K plateau in $[272.8, 279.3]$ K and on the $773$ K plateau in $[765.0, 782.0]$ K.
- Dehydrated core radius $r_{dry}$ and hydrated outer radius $r_{hyd}$, in m: outer radii where $T > 760$ K with $X_W < 0.25$ (`r_dry`) and where $X_W > 0.25$ (`r_hyd`).
- Grid count `Nx`, shell count `Nr`, and relative L2 error, dimensionless: `Nx` is nodes per box side, `Nr` is 1-D shells, and relative L2 error divides root-mean-square $T_{peak}(t) - T_{c,1D}(t)$ by root-mean-square $T_{c,1D}(t) - 170$ K.

!!! details "Test set-up for the two hydrous planetesimal cases"
    - Both cases model a sphere of radius $R_p = 50$ km in a $120$ km box over $210$ steps of $\Delta t = 6000$ yr ($1.26$ Myr; [Governing equations](../explanations/governing_equations.md)):
        - Water-rich case (`hydrous_r50_t1.15_phi0.35`): $\phi_{init} = 0.35 > 0.331288$, formation time $t_{form} = 1.15$ Myr after CAIs, and `hydration_mode = 9` ($\Delta t_r = 200.0$ yr).
        - Water-limited case (`arrhenius_r50_t1.35_phi0.20`): $\phi_{init} = 0.20 < 0.331288$ (capping $X_W$ at `0.5044`), $t_{form} = 1.35$ Myr, and `hydration_mode = 2` ([Bland and Travis, 2017](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
    - Nodes outside $R_p$ hold $T_{space} = 170$ K (`surface_temperature = :fixed`), and rock starts at $170$ K with $X_{W,0} = 0$ and $^{26}\text{Al}/^{27}\text{Al} = 5.0 \times 10^{-5}$.
    - Pore ice melts over $[273.0, 279.0]$ K ($\Delta T_{ice} = 6.0$ K so one $6000$ yr step cannot jump across the band) with $L_f = 3.3355 \times 10^5$ J/kg and $\rho_{ice} = 1000$ kg/m$^3$.
    - Calibrated reaction values $\Delta H_{WD} = 57552$ J/mol and $\Delta S_{WD} = 57552 / 773 \approx 74.453$ J/(mol K) (defaults are $40$ kJ/mol and $60$ J/(mol K)) place $T_{eq}(0) = 773.0$ K in `:univariant` mode ($\Delta T_{dehyd} = 10.0$ K; [Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
    - Dry silicate ($\rho_D^s = 3300$ kg/m$^3$, $M_D = 0.120$ kg/mol), serpentine ($\rho_W^s = 2600$ kg/m$^3$), and fluid ($\rho_f = 1000$ kg/m$^3$, $M_{\text{H}_2\text{O}} = 0.018015$ kg/mol) use Bruggeman two-phase conductivity (`2.6200` W/(m K) at $\phi = 0.35$ from $k_s = 3.0$, $k_f = 2.0$ W/(m K)).
    - Solid and fluid volumetric heat capacities are $3.3 \times 10^6$ and $4.2 \times 10^6$ J/(m$^3$ K).
    - Solid viscosity is $\eta_{solid} = 10^{20}$ Pa s with $k_{\phi,0} = 10^{-18}$ m$^2$, `spherical_metric = true`, `spherical_flow = true`, `fluid_overpressure_coupling = false`, and `thermal_buoyancy = false`.

---

## Thermal plateaus and reaction shells in a 50 km planetesimal, against a 1-D model

**Why this check exists.**
This check fails if `Erebus.jl` omits $273$ K ice latent heat, reacts frozen ice, omits $^{26}$Al volume scaling, disables $773$ K dehydration, or misplaces the reaction fronts.
It also fails if 3-D stoichiometric water inventory drifts past tolerance or if the final thermal step breaks discrete energy balance.

**What it tests.**
The water-rich case (`hydrous_r50_t1.15_phi0.35`) runs at `Nx = 65` ($\Delta x = 1875$ m) for $210$ steps ($1.26$ Myr).
We check 9 recorded metrics plus marker stoichiometry and hydrated-shell width:

- final centre-bin median temperature $T_c$ against 1-D;
- relative L2 error of $T_{peak}(t) - 170$ K over all $210$ steps;
- durations on the $273$ K ice plateau and $773$ K dehydration plateau;
- inner dehydrated radius $r_{dry}$ and outer hydrated radius $r_{hyd}$ (with $r_{hyd} - r_{dry} \ge 3.5 \Delta x$);
- relative stoichiometric 3-D $\text{H}_2\text{O}$ inventory drift under constant marker mass;
- final 2-D thermal step residual and cumulative 1-D discrete enthalpy residual.

**How we know the right answer.**
`solve_hydrous_sphere` in `benchmarks/validation_ice_hydration.jl` integrates `Nr = 800` spherical shells without calling `Erebus.jl`, porting the same discrete marker reaction kernel so 2-D versus 1-D differences isolate spatial discretisation and geometry.
The centre pauses `48000` yr ($8$ steps) on the $273$ K plateau and jumps by about $291$ K upon serpentinization.
It then pauses `558000` yr ($93$ steps) on the $773$ K plateau and warms to `874.46` K as a dry core.
At $1.26$ Myr, the 1-D body has a dry core inside $r_{dry} = 41.81$ km and a serpentine shell out to $r_{hyd} = 49.59$ km.
Lagrangian contraction pulls the outer surface to `49.85` km, leaving a `0.25` km frozen crust of dry olivine and pore ice.

!!! details "The 1-D coupled spherical hydrous planetesimal model"
    Each step $\Delta t$ updates enclosed-mass gravity $g(r)$ and hydrostatic pore pressure $P_f(r)$ from bulk density $\rho_{bulk} = (1 - \phi)\rho_s(X_W) + \phi \rho_f$.
    Picard passes evaluate $X_W^{(k)}$, porosity $\phi^{(k)}$, density ratio $RV$, reaction heat rate $\text{DHP}$, and damping capacity $C_{rxn} \ge 0$ (retaining $0.85 C_{rxn}$ after pass $6$ above $700$ K to suppress kink chatter).
    Pore-ice fusion over $[T_{melt}, T_{melt} + \Delta T_{ice}]$ adds enthalpy rate $Q_{ice} = -\phi \rho_{ice} L_f (f_{liq}(T^{(k+1)}) - f_{liq}(T^n)) / \Delta t$ and slope capacity $C_{ice} \ge 0$.
    A tridiagonal solve repeats until $|T^{(k+1)} - T^{(k)}|$ and $C_{rxn}|T^{(k+1)} - T^{(k)}| / (\rho c_p)$ fall below $10^{-3}$ K (raising an error if `200` passes do not converge), then updates $V_i \leftarrow V_i / RV_i$.

**Why it matters.**
The $273$ K and $773$ K plateaus control liquid-water lifetimes and whether planetesimals keep hydrated mantles around dry cores ([Grimm and McSween, 1989](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

```@raw html
<div class="validation-fig-light">
```
![Peak and central temperature evolution with 273 K and 773 K plateaus and final radial wet-silicate profiles in the 1-D model and in Erebus at Nx = 65 and Nx = 129.](../assets/validation_ice_hydration_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Peak and central temperature evolution with 273 K and 773 K plateaus and final radial wet-silicate profiles in the 1-D model and in Erebus at Nx = 65 and Nx = 129.](../assets/validation_ice_hydration_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) plots temperature $T_c$ in K against time after formation $t - t_{form}$ in Myr, drawing 2-D markers every $9$ steps ($54$ kyr).
The water-rich case ($\phi_0 = 0.35$) uses a solid blue 1-D curve, orange diamonds (`Nx = 65`), and open blue circles (`Nx = 129`), where the `6.0` K tolerance on final $T_c$ is smaller than one marker symbol.
The water-limited case ($\phi_0 = 0.20$) uses a dashed green 1-D curve, magenta squares (`Nx = 65`), and open green triangles (`Nx = 129`), while the red dash-dot curve turns off dehydration.
Panel (b) plots final $X_W$ against $r / R_p$ from $0.70$ to $1.00$, marking 1-D $r_{dry} / R_p = 0.836$ and $r_{hyd} / R_p = 0.992$ with vertical dotted lines.
A pass means the orange diamonds step down at the solid blue fronts within `1.25` cells.

**Known limit.**
The `0.25` km unmelted crust (`49.59` to `49.85` km) is thinner than one `1875` m cell at `Nx = 65`, though fixed outer P-nodes keep near-surface markers frozen ($X_W = 0$).
Stoichiometric 3-D water inventory drifts by $2.6 \times 10^{-6}$ to $5.1 \times 10^{-6}$ in the recorded runs (`<= 2.5e-4`).
Because step $210$ has already finished interior ice melting, active-band ice enthalpy balance is checked in Case 4.

!!! details "Test details"
    - Reference: `hydrous_reference_solution` and `run_hydrous_case` in `benchmarks/validation_ice_hydration.jl`.
    - Tolerance:
        - final centre temperature $T_c$: inside `6.0` K of 1-D;
        - peak trajectory relative L2 error: at most `0.01` (a hydration jump that comes $1$ step too early gives `0.0363`);
        - ice-fusion $273$ K plateau duration: inside $1$ time step (`6000.0` yr) of 1-D;
        - dehydration $773$ K plateau duration: inside `60000.0` yr of 1-D;
        - reaction radii $r_{dry}$ and $r_{hyd}$: inside `1.25` cells (`2343.75` m) of 1-D;
        - stoichiometric 3-D water drift at most `2.5e-4`;
        - final thermal step residual at most `1.0e-3` and 1-D enthalpy residual at most `2.0e-3`.
    - Test id: testset "Live Nx = 65 CI record, static suite record, exporter CLI and asset catalog" in `test/test_validation_ice_hydration.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/ice_hydration.toml`.

---

## A finer grid and water-limited alteration

**Why this check exists.**
Case 1 checks only water-rich ($\phi_0 = 0.35$) alteration at `Nx = 65`.
This suite record checks grid convergence at `Nx = 129` and water-limited ($\phi_0 = 0.20 < 0.331288$) alteration (`hydration_mode = 2`), where pore water caps $X_W$ at `0.5044` as $\phi$ reaches $\phi_{min} = 10^{-4}$.

**What it tests.**
CI checks `benchmarks/records/ice_hydration_suite.toml` against `suite_config_sha256` (covering all `SimulationConfig` sections), tolerances, and pinned 1-D references recomputed in the test suite:

- water-rich case (`hydrous_r50_t1.15_phi0.35`) at `Nx = 129` ($\Delta x = 937.5$ m), including `ice_plateau_yr_nx129` and `dehyd_plateau_yr_nx129`;
- water-limited case (`arrhenius_r50_t1.35_phi0.20`) at `Nx = 65` ($\Delta x = 1875$ m);
- water-limited case at `Nx = 129` ($\Delta x = 937.5$ m).

Tests verify that $T_c$ stays within `0.5` K of 1-D in all 3 recorded runs.
In these runs the temperature jump of the hydration comes in the same time step as in 1-D.
Tests also verify that twice as many cells per side (`Nx = 129` instead of `65`) cut the error of $r_{dry}$ at least to half in both cases.
The water-limited error of $r_{dry}$ falls from $499$ m to $31$ m.
At `Nx = 129`, both plateaus of the water-rich case have the length of the 1-D plateaus.
CI also runs the water-limited case live at `Nx = 25`, checking $T_c$ within `10.0` K of 1-D and peak $X_W$ in $[0.48, 0.52]$.
With our parameters, the rate law of [Bland and Travis (2017)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) (Eq. 14) gives a hydration time of $96$ kyr at $279$ K and porosity $\phi = 0.20$.
At this porosity the hydration time exceeds the $6000$ yr time step at $319$ K and falls below it at $320$ K.
At this porosity and with this time step, the reaction still uses all pore water of a cell in the step in which it starts.
This holds also just above $279$ K.
The hydration time does not limit the wet fraction itself.
It sets how far $\ln[(1 - X_W)/X_W]$ moves in 1 step from its present value toward its equilibrium value.
The share of this distance is the time step divided by the hydration time, but at most 1.
Dry rock starts at $\ln 9999 \approx 9.2$, because the rate law takes $X_W$ as $10^{-4}$ or more.
The equilibrium value at $280$ K is far below 0.
So a small share of the distance is enough to use all pore water.
At $280$ K, 1 step of $6000$ yr does so.
1 step of $600$ yr does not, but 10 such steps use almost all of it.
This suite therefore tests the water-limited stoichiometric ceiling.
Case 4 tests the reaction rate itself with short steps.

**How we know the right answer.**
Each run is compared against `solve_hydrous_sphere` at `Nr = 800` and $\Delta t = 6000$ yr.
At $\phi_0 = 0.20$, hydration stops at $X_{W,max} = 0.5044$, giving a $+186$ K jump, `30000` yr and `354000` yr 1-D plateaus, and a `921.55` K core.

**Why it matters.**
Initial ice-to-rock ratio sets whether alteration exhausts pore water early or converts all dry silicate into serpentine ([Grimm and McSween, 1989](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Bland and Travis, 2017](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

**How to read the plot.**
In panel (a) above, `Nx = 65` and `Nx = 129` make the jump above $279$ K in the same time step as 1-D.
Their relative L2 errors stay below `1.0e-3`.
In panel (b), the $\phi_0 = 0.20$ mantle shelf follows the horizontal dotted line at $X_W = 0.5044$.

```@raw html
<!-- VALIDATION_RECORD_START: ice_hydration_suite -->
```

**Validation record**: `benchmarks/records/ice_hydration_suite.toml` (Source commit `16ffcb13`, config SHA-256 `11c296c27ac0`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `hydrous_r50_t1.15_phi0.35` | Median final temperature of rock markers in the centre bin against the 1-D reference (Nx=129) | 129 | `8.7460e+02` | `8.7446e+02` | `atol=4.00e+00, rtol=0.00e+00` | K | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Relative L2 error of the telemetry peak temperature rise above 170 K over all steps (Nx=129) | 129 | `7.3669e-05` | `0.0000e+00` | `<= 1.00e-03` | dimensionless | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Duration spent on the 273 K pore-ice fusion plateau against the 1-D reference (Nx=129) | 129 | `4.8000e+04` | `4.8000e+04` | `atol=6.00e+03, rtol=0.00e+00` | yr | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Duration spent on the 773 K univariant serpentine dehydration plateau against 1-D (Nx=129) | 129 | `5.5800e+05` | `5.5800e+05` | `atol=4.80e+04, rtol=0.00e+00` | yr | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Radius of the inner dehydrated core (T > 760 K, X_W < 0.25) against 1-D (Nx=129) | 129 | `4.1719e+04` | `4.1812e+04` | `atol=1.17e+03, rtol=0.00e+00` | m | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Outer radius of the hydrated serpentine mantle (X_W > 0.25) against 1-D (Nx=129) | 129 | `4.9609e+04` | `4.9594e+04` | `atol=1.17e+03, rtol=0.00e+00` | m | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Relative stoichiometric 3-D H2O inventory drift under constant marker mass (Nx=129) | 129 | `2.9151e-06` | `0.0000e+00` | `<= 2.50e-04` | dimensionless | **PASS** |
| `arrhenius_r50_t1.35_phi0.20` | Median final centre temperature of the water-limited pseudo-Arrhenius kinetic case against 1-D (Nx=65) | 65 | `9.2186e+02` | `9.2155e+02` | `atol=6.00e+00, rtol=0.00e+00` | K | **PASS** |
| `arrhenius_r50_t1.35_phi0.20` | Relative L2 error of telemetry peak temperature rise on the water-limited kinetic case (Nx=65) | 65 | `1.7848e-04` | `0.0000e+00` | `<= 1.00e-02` | dimensionless | **PASS** |
| `arrhenius_r50_t1.35_phi0.20` | Inner dehydrated core radius of the water-limited pseudo-Arrhenius kinetic case against 1-D (Nx=65) | 65 | `4.1250e+04` | `4.1749e+04` | `atol=2.34e+03, rtol=0.00e+00` | m | **PASS** |
| `arrhenius_r50_t1.35_phi0.20` | Relative stoichiometric 3-D H2O drift on the water-limited pseudo-Arrhenius kinetic case (Nx=65) | 65 | `4.1697e-06` | `0.0000e+00` | `<= 2.50e-04` | dimensionless | **PASS** |
| `arrhenius_r50_t1.35_phi0.20` | Median final centre temperature of the water-limited pseudo-Arrhenius kinetic case against 1-D (Nx=129) | 129 | `9.2186e+02` | `9.2155e+02` | `atol=4.00e+00, rtol=0.00e+00` | K | **PASS** |
| `arrhenius_r50_t1.35_phi0.20` | Relative L2 error of telemetry peak temperature rise on the water-limited kinetic case (Nx=129) | 129 | `1.6076e-04` | `0.0000e+00` | `<= 1.00e-03` | dimensionless | **PASS** |
| `arrhenius_r50_t1.35_phi0.20` | Inner dehydrated core radius of the water-limited pseudo-Arrhenius kinetic case against 1-D (Nx=129) | 129 | `4.1719e+04` | `4.1749e+04` | `atol=1.17e+03, rtol=0.00e+00` | m | **PASS** |
| `arrhenius_r50_t1.35_phi0.20` | Relative stoichiometric 3-D H2O drift on the water-limited pseudo-Arrhenius kinetic case (Nx=129) | 129 | `5.1068e-06` | `0.0000e+00` | `<= 2.50e-04` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: ice_hydration_suite -->
```

!!! details "Test details"
    - Reference: `hydrous_reference_solution` and `arrhenius_reference_solution` in `benchmarks/validation_ice_hydration.jl`, verified against `SUITE_REFERENCE_VALUES` to `1e-12`.
    - Tolerance:
        - centre temperature $T_c$: inside `4.0` K at `Nx = 129` (`6.0` K at `Nx = 65`, `10.0` K at live `Nx = 25`);
        - The relative L2 error of the temperature history must stay at or below `0.01` at 65 nodes and `0.001` at 129 nodes.
          A hydration jump that comes 1 step too early gives `0.0234` in the water-limited case.
        - water-rich `Nx = 129` plateaus: inside `6000.0` yr ($273$ K) and `48000.0` yr ($773$ K);
        - closer limits of the test on the values in the table: $T_c$ inside `0.5` K, relative L2 error at `Nx = 65` below `1.0e-3`, and both `Nx = 129` plateaus as long as in 1-D;
        - front radii: inside `1.25` cells (`1171.875` m at `Nx = 129`, `2343.75` m at `Nx = 65`);
        - stoichiometric 3-D water drift: at most `2.5e-4`.
    - Test id: testset "Live Nx = 65 CI record, static suite record, exporter CLI and asset catalog" in `test/test_validation_ice_hydration.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/ice_hydration_suite.toml` (regenerate with `julia --project=. scripts/run_validation_ice_hydration.jl <run_dir>` then `julia --project=. tools/export_validation_ice_hydration.jl --suite <run_dir>`).

---

## Runs with one wrong setting

**Why this check exists.**
Nominal tolerances are useful only if turning off any one physical coupling or the 3-D spherical metric causes a large failure.

**What it tests.**
Six control comparisons run in `evaluate_mutant_controls` and `planar_vs_spherical_hydrous_check` against a coarse `Nx = 25` nominal baseline:

- turning off pore-ice latent heat (`ice_latent_heat = false`);
- lowering the liquid-water threshold below $170$ K (`T_melt_ice = 150.0`, `ice_latent_heat = false`) on step $1$;
- omitting anhydrous silicate volume scaling $f_{D,vol}(X_W)$ in a 1-D sensitivity run (`scale_xw = false`; Case 1 also fails at `986` K if removed in `src/`);
- turning off serpentine dehydration (`dehydration_active = false`);
- switching `equilibrium_mode` from `:univariant` to `:solid_solution` ([Gerya, 2019](../reference/bibliography.md#Primary-References));
- turning off 3-D spherical geometry (`spherical_metric = false`, `spherical_flow = false`) on a $12$ km body formed at $0.90$ Myr.

**How we know the right answer.**
The 1-D model with the same setting gives the expected values of the baseline and of the $12$ km sphere.
It also gives them for the runs without ice heat, with the low threshold, without dehydration and with `:solid_solution`.
The baseline reproduces the 1-D ice plateau (`48000` yr) within $1$ time step and the 1-D final $T_c$ (`874.46` K) within `2.0` K.
Its $773$ K plateau is shorter than in 1-D, because the cells are $5$ km wide.
This plateau grows on finer grids, and at `Nx = 129` it has its 1-D length.
Hydration needs a temperature above the threshold $T_{hyd,min}$, which is $279.0$ K here.
Setting `ice_latent_heat = false` lowers this threshold to $273.0$ K, and the centre then has no plateau (`0.0` yr).
In 1-D the centre passes $284$ K `48000.0` yr earlier without ice heat, and `Erebus.jl` follows within $1$ time step.
Lowering the threshold to $150$ K hydrates the frozen $170$ K crust to $X_W \approx 1.0$ in step $1$.
The peak temperature then jumps to `467.1` K in 1-D.
Without $f_{D,vol}$, a hydrated parcel gets `1.45977` times its true $^{26}$Al power ($+46$ percent), cutting the 1-D $773$ K plateau from `558000` to `390000` yr (`168000` yr shorter) and raising 1-D $T_c$ by `107.5` K to `981.95` K.
Without dehydration, the 1-D plateau at $773$ K lasts only `18000.0` yr and the centre reaches `1202.4` K.
`Erebus.jl` follows within $1$ time step and `2.0` K, and it keeps $r_{dry} = 0.0$ m.
Ideal `:solid_solution` widens the $10$-to-$90$ percent equilibrium span from `11.0` K to `404` K (`621` to `1024` K).
The 1-D core then keeps $X_W = 0.184$ and has a `60000` yr plateau.
On the $12$ km body, `Erebus.jl` as a sphere matches the 1-D reference (`794.0` K) within `12.0` K.
A 2-D cylinder loses less heat ($2 / R_p$ cooling), and its centre ends at least `40.0` K hotter.

**Why it matters.**
Each control isolates one mechanism needed to model thermal and volatile evolution in icy planetesimals ([Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

**How to read the plot.**
The red dash-dot curve in panel (a) shows `dehydration_active = false` at `Nx = 65`, passing $773$ K without a plateau to `1202.4` K.
The test checks the same setting at `Nx = 25`.
The other five controls compare single values without a curve of their own.

!!! details "Test details"
    - Reference: `evaluate_mutant_controls` and `planar_vs_spherical_hydrous_check` in `benchmarks/validation_ice_hydration.jl`.
    - Tolerance:
        - hydration onset (first step with a peak above $284$ K): inside $1$ time step of 1-D, with and without ice;
        - missing ice latent heat: $273$ K plateau `0.0` yr, against `48000.0` yr inside $1$ time step with ice;
        - sub-freezing step $1$: crust $X_W \ge 0.95$ and peak temperature inside `2.0` K of 1-D (`467.1` K);
        - unscaled $^{26}$Al: 1-D $T_c$ shift inside `0.5` K of `107.5` K and plateau shift inside $1$ time step of `168000` yr (in any case at least `95.0` K and `120000.0` yr);
        - disabled dehydration: $T_c$ shift from `200.0` to `550.0` K, $773$ K plateau at least `200000.0` yr shorter, and $r_{dry} = 0.0$ m;
        - disabled dehydration against 1-D: $T_c$ inside `2.0` K and $773$ K plateau inside $1$ time step;
        - ideal `:solid_solution`: equilibrium width inside `1.0` K of `404` K, versus `11.0` K inside `0.05` K;
        - ideal `:solid_solution` against 1-D: core $X_W$ inside `0.005` and plateau inside $1$ time step;
        - cylinder versus sphere: 2-D sphere inside `12.0` K of 1-D (`794.0` K) and cylinder `40.0` to `120.0` K hotter.
    - Test id: testset "5 mutant discrimination guards and 3-D vs 2-D geometry" in `test/test_validation_ice_hydration.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_ice_hydration.jl")'`.

---

## Parcel and short-step checks: 273 K plateau, reaction kinetics, hydration jump, 773 K plateau, and cycle balance

**Why this check exists.**
Case 1's final step no longer has melting ice in the interior, and `6000` yr steps do not separate slow from fast hydration kinetics.
This case checks active-band ice melting, short-step kinetic activation, exothermic jumps, and closed-form plateau integrals.

**What it tests.**
Five checks run in `erebus_active_band_checks` and `zero_d_*`:

- running `Erebus.jl` (`Nx = 17`, $21$ steps) into active $[273, 279]$ K melting (`T_peak` in $[274, 278.5]$ K) and checking `thermal_ice_step_energy_residual`;
- running 1-step (`200` yr) `Erebus.jl` serpentinization (`Nx = 13`, $\phi_0 = 0.35$) to compare `hydration_mode = 2` at $280$ K and $310$ K against instantaneous `mode = 9` at $280$ K;
- running 1-step adiabatic `Erebus.jl` jumps at $\phi_0 = 0.35$ and $\phi_0 = 0.20$ against stoichiometric formulas;
- integrating 0-D $^{26}$Al decay over $[273, 273 + \Delta T_{ice}]$ K ($\Delta T_{ice} \in \{2.0, 6.0\}$ K) and $[766, 780]$ K, plus checking $T_{eq}(2.2\text{ MPa}) - T_{eq}(0)$;
- running a 4-shell 1-D sphere warmed by an $850$ K surface from $170$ K through full hydration ($X_W \ge 0.999$) to dry rock (`1028.8` K).

**How we know the right answer.**
Active-band `Erebus.jl` ice melting gives residual `1.31e-4` (`<= 2.0e-4`), jumping to `0.52` (`>= 0.30`) if ice enthalpy is omitted.
Over one `200` yr step at $280$ K, `hydration_mode = 2` stays kinetically suppressed ($X_W = 2.24 \times 10^{-4}$, $\Delta T = 0.06$ K), whereas warming to $310$ K or switching to `mode = 9` drives full conversion ($\Delta T = 291.25$ K).
At $\phi_0 = 0.35$, melting absorbs `1.167425e8` J/m$^3$, giving exact durations of `39950` yr ($2.0$ K) and `44712` yr ($6.0$ K) with cumulative energy error below $10^{-12}$.
Step-start-volume stoichiometry gives jumps of `284.55` K ($\phi_0 = 0.35$, $\phi_1 = 0.02868$, $RV = 1.02371$) and `183.51` K ($\phi_0 = 0.20$, $X_W = 0.50438$); `Erebus.jl` defines reaction rate per post-reaction volume $V_1 = V_0 / RV$, multiplying those jumps by $RV$ to `291.29` K and `186.19` K.
At $P_f = 2.2$ MPa, $\Delta V_{WD}$ shifts $T_{eq}$ by `+0.038` K above `773.0` K, the $[766, 780]$ K integral gives `500434` yr (`506000` yr numerical), and 4-shell mass and midpoint $^{26}$Al drifts stay below $10^{-13}$.

**Why it matters.**
Direct active-band and short-step checks verify phase-change energy closure and [Bland and Travis (2017)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) thermal activation where coarse `6000` yr endpoints cannot.

**How to read the plot.**
No separate figure is drawn because each check compares scalar integrals and 1-step jumps within numerical tolerances.

!!! details "Test details"
    - Reference: `erebus_active_band_checks`, `zero_d_ice_plateau_check`, `zero_d_hydration_jump_check`, `zero_d_dehydration_plateau_check`, and `zero_d_cycle_conservation_check`.
    - Tolerance:
        - active-band `Erebus.jl` ice residual at most `2.0e-4` (and at least `0.30` if ice enthalpy is omitted);
        - short-step `mode = 2` jump at most `1.0` K at $280$ K versus at least `250.0` K at $310$ K and for `mode = 9`;
        - 0-D ice energy error and 4-shell mass and midpoint/$T_{final}$ $^{26}$Al drifts: at most `1e-12` and `1e-13` (4-shell step residual `<= 1e-5`, $T_{final} = 1028.8 \pm 2.0$ K);
        - exothermic $\Delta T_{hyd}$: `atol = 1.5` K (0-D), `atol = 2.5` K (2-D against 0-D), and 2-D inside stoichiometric (`284.55`, `183.51` K) to `RV`-scaled (`291.29`, `186.19` K) bounds;
        - plateau durations: `rtol = 2.5e-2` on $273$ K (`39950`, `44712` yr) and `rtol = 1.5e-2` on $773$ K (`500434` yr, mean $T$ in $[771, 776]$ K), plus $T_{eq}$ shift `0.038` $\pm$ `0.002` K.
    - Test id: testset "0-D analytical plateaus, exothermic jump and parcel conservation" in `test/test_validation_ice_hydration.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_ice_hydration.jl")'`.

---

## Constitutive parity and literal guards of the 1-D model

**Why this check exists.**
If `Erebus.jl` and `solve_hydrous_sphere` differed in conductivity, $^{26}$Al power, kinetics, or reaction thermodynamics, spatial grid error could hide a formula mismatch.

**What it tests.**
Pointwise parity against `Erebus.jl` and domain-error contracts are checked for:

- `ktotal_bruggeman_1d` against `Erebus.ktotal` (`2.6200` W/(m K) at $\phi = 0.35$, between harmonic `2.5532` and arithmetic `2.65` W/(m K));
- `radiogenic_heating_1d` against `Erebus.radiogenic_heating!` at $X_W \in \{0.0, 0.50, 0.9999\}$, plus the `1.45977` unscaled-to-scaled ratio;
- `reaction_timescale_1d` against `Erebus.compute_Δtreaction` for `mode = 2` at $T \in \{280, 320, 370\}$ K;
- `dehydration_equilibrium_T_1d`, `max_wet_fraction_1d`, and `reaction_step_cell_1d` against `Erebus._dehydration_equilibrium_temperature`, `Erebus.compute_gibbs_free_energy`, and `Erebus.perform_thermochemical_reaction!` (for $X_{W,0} \in \{0, 10^{-4}, 0.05, 0.95\}$);
- `check_reference_literals_match_config` rejecting perturbed $L_f$, $\rho_{ice}$, $\Delta H_{WD}$, $\Delta T_{ice}$, $\Delta T_{dehyd}$, or $\Delta t_r$.

**How we know the right answer.**
Conductivity, $^{26}$Al decay, and kinetic laws are coded from published formulas, while `reaction_step_cell_1d` ports `Erebus.jl`'s discrete marker kernel.
For each start composition, dry rock ($X_{W,0} = 0$) included, the two match to `1e-12`.

**Why it matters.**
Verifying exact constitutive parity ensures that 2-D versus 1-D residuals measure only spatial discretisation, spherical geometry, and Stokes-Darcy coupling.

**How to read the plot.**
No separate figure is drawn because this case checks pointwise function parity and exception contracts on invalid inputs.

!!! details "Test details"
    - Reference: `Erebus.ktotal`, `Erebus.radiogenic_heating!`, `Erebus.compute_Δtreaction`, `Erebus.compute_gibbs_free_energy`, `Erebus.perform_thermochemical_reaction!`, and `check_reference_literals_match_config`.
    - Tolerance: `rtol = 1e-12` to `1e-14` on constitutive parity, and `DomainError` or `ArgumentError` on invalid inputs.
    - Test id: testset "1-D reference constitutive laws, literal guards and domain contracts" in `test/test_validation_ice_hydration.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_ice_hydration.jl")'`.

---

## Water budget of a heated rock body

**Why this check exists.**
This check fails if the code counts the water of a reaction 2 times, or not at all.
It also fails if the vent counter differs from the water that leaves the pores by more than $0.5$ percent of the water at the start.

**What it tests.**
A rock body of $7$ km radius starts at $655$ K, with almost all of its rock hydrated ($X_W = 0.95$) and with nearly closed pores ($\phi = 0.01$).
Strong $^{26}$Al heating takes the body past $667$ K, the middle of the temperature range in which serpentine breaks down without pore pressure.
The freed water fills the pores, flows through the rock and leaves through the vents at the surface.
After each step we sum the bound water, the pore water and the vented water.

This case has its own parameters:

| Parameter | Value |
| :--- | :--- |
| Body radius, box side, nodes per side | $7$ km, $20$ km, $9$ |
| Start temperature, $X_W$, $\phi$ | $655$ K, $0.95$, $0.01$ |
| Initial ratio $^{26}\text{Al}/^{27}\text{Al}$, start time | $2 \times 10^{-4}$, $0.5$ Myr |
| Rock permeability at the reference porosity | $10^{-16}$ m$^2$ |
| Reaction time in both directions | $10^{12}$ s |
| Reaction values | default: $\Delta H_{WD} = 40$ kJ/mol, $\Delta S_{WD} = 60$ J/(mol K) |
| Time step, number of steps | at most $1000$ yr, $150$ |

The 15 short runs include 4 pairs that compare connected cells with closed controls.
They cover hydration, dehydration, an incompressible body, planar flow and vents.
Other tests in the same file check where the water goes: a flux through 1 cell face must move the water by 1 cell in the direction of the flux.

**How we know the right answer.**
Water is conserved.
No water enters the body, so the sum of the 3 parts must stay at its value at the start, and this law needs no model solution.
The check reads each saved output and counts the water from the amount of rock, $X_W$ and $\phi$ of each marker.
This sum uses the saved marker data and vented mass.
A separate check reads the water budget from the saved state and tests its final balance.

**Why it matters.**
The pore water sets how much water a planetesimal loses to space, and how much heat the flow carries.
A run that makes or loses water at each reaction step gives a wrong water content for the whole body.

```@raw html
<div class="validation-fig-light">
```
![Bound, pore and vented water of the heated rock body against time, and the error of their sum for each step.](../assets/validation_water_budget_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Bound, pore and vented water of the heated rock body against time, and the error of their sum for each step.](../assets/validation_water_budget_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the water in percent of the water at the start, against the time in kyr.
The blue line is bound water, the dashed green line is pore water, and the orange line is vented water.
The black line (light grey in the dark version) is their sum.
It must stay flat.
Panel (b) shows the absolute error of the sum at each step, relative to the start, on a logarithmic axis where a dot at the lowest level stands for $0$.
A pass means that all dots lie below the dashed orange line at $0.5$ percent.
The dots lie near $10^{-15}$, which is the rounding error of the computer.

**Known limit.**
The check counts pore water at $1000$ kg/m$^3$, as the code does, so it cannot test the density of the water.
It does not test how fast the water leaves.
A sum over the whole body also cannot show where the water is, so this case does not see water that moves to the wrong marker.

!!! details "Test details"
    - Reference: the water at the start, from `water_budget_of_outputs` in `benchmarks/validation_water_budget.jl`.
    - The relative error of the sum must stay below `5.0e-3` for the heated body and `1.0e-10` for all 15 short runs.
    - The heated body and 11 short runs must keep the absolute [water budget](../howto/outputs.md#Water-Budget-in-the-Telemetry-File) remainder below `1.0e-12`.
    - The heated body and 8 short runs also test the limit of `1.0e-3` on the counted fraction.
    - In the heated body, the final water mass must agree with the marker sum to a relative tolerance of `1.0e-9`.
    - The heated body must also complete all $150$ steps, free more than $90$ percent of its bound water, and vent between $5$ and $100$ percent of the water at the start.
    - Test id: testset "Water budget of a rock body" in `test/test_water_budget.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_water_budget.jl")'`.

---

## The 1-D model over planetesimal radius and formation time

**Why this check exists.**
Cases 1 and 2 sample two points at $R_p = 50$ km.
This sweep evaluates `solve_hydrous_sphere` alone over a 4-by-4 grid of $(R_p, t_{form})$; a fault in `src/` does not make this table fail.

**What it tests.**
`hydrous_regime_table` integrates $1.26$ Myr (`Nr = 300`, $\phi_{init} = 0.35$) over $R_p \in \{10, 30, 50, 100\}$ km and $t_{form} \in \{0.85, 1.15, 1.65, 2.30\}$ Myr, using $\Delta t = 6000$ yr for $t_{form} \le 1.15$ Myr ($\Delta T_{ice} = 7.5$ K at $0.85$ Myr, $6.0$ K at $1.15$ Myr) and $\Delta t = 4000$ yr ($\Delta T_{ice} = 6.0$ K) for $t_{form} \ge 1.65$ Myr.

**How we know the right answer.**
Smaller and later-formed bodies cool faster or accrete less live $^{26}$Al ([Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
There is no independent external benchmark for all 16 cells; the test asserts strict cooling with $t_{form}$, enthalpy residuals at most `2.0e-3`, and pins all 16 pairs so any change to the 1-D model is caught.

**Why it matters.**
The sweep maps where conductive icy planetesimals stay hydrated throughout their interiors versus where cores cross $773$ K and dehydrate.

**How to read the plot.**
No separate figure is drawn because all 16 pairs of $(r_{dry}\text{ km}, T_{c,max}\text{ K})$ are tabulated directly below.

| Radius $R_p$ (km) | $t_{form} = 0.85$ Myr ($r_{dry}$ km, $T_{c,max}$ K) | $t_{form} = 1.15$ Myr ($r_{dry}$ km, $T_{c,max}$ K) | $t_{form} = 1.65$ Myr ($r_{dry}$ km, $T_{c,max}$ K) | $t_{form} = 2.30$ Myr ($r_{dry}$ km, $T_{c,max}$ K) |
| :---: | :---: | :---: | :---: | :---: |
| 10 | `0.33`, `776.3` | `0.00`, `704.5` | `0.00`, `617.2` | `0.00`, `569.3` |
| 30 | `23.80`, `1113.3` | `21.40`, `874.5` | `0.00`, `772.0` | `0.00`, `672.5` |
| 50 | `44.17`, `1113.3` | `41.83`, `874.5` | `0.00`, `772.0` | `0.00`, `672.7` |
| 100 | `94.33`, `1113.3` | `92.00`, `874.5` | `0.00`, `772.1` | `0.00`, `672.7` |

At $t_{form} = 2.30$ Myr, all bodies melt pore ice and hydrate their interiors ($r_{hyd} = 9.66$ km on $10$ km and `98.56` km on $100$ km) while staying below $773$ K ($r_{dry} = 0.00$ km).
At $t_{form} = 1.65$ Myr, $30$ to $100$ km bodies reach `772.0` to `772.1` K without crossing $X_W < 0.25$, while $10$ km peaks at `617.2` K.
At $t_{form} \le 1.15$ Myr, bodies of $R_p \ge 30$ km dehydrate inner cores of `21.40` to `94.33` km inside hydrated mantles.

!!! details "Test details"
    - Reference: `hydrous_regime_table` in `benchmarks/validation_ice_hydration.jl` (`Nr = 300`, $1.26$ Myr span).
    - Tolerance: `atol = 0.05` km on all $16$ pinned $r_{dry}$ values and `r_hyd` endpoints (`9.66`, `98.56` km), `atol = 0.2` K on all $16$ pinned $T_{c,max}$ values, strict monotonicity with $t_{form}$, and enthalpy residual at most `2.0e-3`.
    - Test id: testset "1-D regime sweep across planetesimal radius and formation time" in `test/test_validation_ice_hydration.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_ice_hydration.jl")'`.

---

## Melting front and heat balance of rock with pore ice

**Why this check exists.**
This check fails if the code loses or creates heat of fusion when it moves the temperature between the markers and the grid.
It also fails if a melting front moves at the wrong speed.

**What it tests.**
A square box of $40$ km holds rock with $20$ percent of pore ice.
At time $0$ the left half is warm and the right half is cold, so the warm rock melts the ice of the cold rock.
Heat moves by conduction only: no water flows, and no $^{26}$Al decays.
Erebus takes the exact temperature at $0.1$ Myr as its start.
It runs the front to $0.6$ Myr with different numbers of time steps.
A second set of runs moves the rock by $2.5$ km across the front.

A third set of runs balances the heat in a rock box of $60$ km that $^{26}$Al heats while its ice melts.
No heat leaves this box, because it holds no air.

These cases have their own parameters:

| Parameter | Value |
| :--- | :--- |
| Temperature of the warm half and of the cold half at time $0$ | $330$ K, $265$ K |
| Nodes per side of the front, cell size | $65$, $625$ m |
| Porosity, melting range of the ice | $0.2$, $273$ to $275$ K |
| Conductivity and heat capacity of the rock with its pores | $5.57$ W/(m K), $2.84 \times 10^6$ J/(m$^3$ K) |
| Heat of fusion of the pore ice | $6.67 \times 10^7$ J/m$^3$ of rock |
| Closed box: nodes per side, model time, time steps | $33$, $64$ kyr, $1$, $4$ and $16$ kyr |

**How we know the right answer.**
The front has an exact solution.
Let $x$ be the distance from the middle of the box in m, and $t$ the time in s.
When the rock moves, $x$ counts from the middle of the moving rock.
The temperature then depends on $s = x / \sqrt{t}$ in m s$^{-1/2}$ alone.
Inside the melting range, the heat of fusion $6.67 \times 10^7$ J/m$^3$ spreads over $2$ K and adds to the heat capacity.
So there are 3 zones with constant values, and an error function solves the heat equation in each of them.
The heat flux must be the same on both sides of each zone limit, and this gives the positions of the 2 limits.
The point at $274$ K moves from $2166$ m to $5306$ m.
The exact solution holds for rock without ends, while the box ends at $20$ km from its middle.
A box of $80$ km has its ends twice as far away.
With $40$ steps it puts the front $3.7$ m from its place in the box of $40$ km, which is $0.006$ of a cell.
This difference holds both the longer distance to the ends and the other random places of the markers.

The closed box needs no solution, because heat is conserved.
In each step the markers must gain the heat that the change of the grid brings to them.
The test adds up this heat with the weights of the markers in their cells.
It also adds the cooling that the temperature limits left in the markers.
A second sum takes the heat from the thermal solve itself: its heat capacity, its pore ice and the volume of its cells.
The solve gives each cell the heat of 16 markers.
The markers have random places, so their weights in a cell add up to 14.6 to 17.6.
The 2 sums must therefore agree to 0.1 percent of the exchanged heat only.
In the whole run the markers must gain the heat of the $^{26}$Al decay to $1$ percent.

!!! details "The exact solution of the front"
    The front separates 3 zones at the limits $s_1 < s_2$ in m s$^{-1/2}$: rock with melted, melting and frozen pore ice.
    With the error function $\mathrm{erf}$, the temperature in the zones is

    $$T = T_\mathrm{warm} - (T_\mathrm{warm} - T_h) \frac{1 + \mathrm{erf}(s/a)}{1 + \mathrm{erf}(s_1/a)}, \qquad s < s_1$$

    $$T = T_h - (T_h - T_m) \frac{\mathrm{erf}(s/b) - \mathrm{erf}(s_1/b)}{\mathrm{erf}(s_2/b) - \mathrm{erf}(s_1/b)}, \qquad s_1 \le s < s_2$$

    $$T = T_\mathrm{cold} + (T_m - T_\mathrm{cold}) \frac{1 - \mathrm{erf}(s/a)}{1 - \mathrm{erf}(s_2/a)}, \qquad s \ge s_2$$

    Here $T_\mathrm{warm} = 330$ K and $T_\mathrm{cold} = 265$ K are the temperatures of the 2 halves at time $0$.
    The melting range goes from $T_m = 273$ K to $T_h = 275$ K.
    The scales are $a = 2\sqrt{k/C}$ and $b = 2\sqrt{k/(C + \phi \rho_{ice} L_f/(T_h - T_m))}$ in m s$^{-1/2}$.
    The conductivity $k$ and the volumetric heat capacity $C$ of the rock with its pores are in the table.
    The heat of fusion of the pore ice per volume of rock is $\phi \rho_{ice} L_f$, also in the table.
    The conductivity is the same in all zones, so $\mathrm{d}T/\mathrm{d}s$ must be the same on both sides of $s_1$ and of $s_2$.
    These 2 conditions give $s_1$ and $s_2$, which `front_solution` finds by bisection.

**Why it matters.**
Melting ice holds the temperature of a young planetesimal near $273$ K for tens of kyr.
A code that loses heat of fusion at each step melts the ice too early, and this error grows with the number of steps.

```@raw html
<div class="validation-fig-light">
```
![Temperature across the melting front from the exact solution and from Erebus, and the error of the front against the number of time steps.](../assets/validation_ice_melting_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Temperature across the melting front from the exact solution and from Erebus, and the error of the front against the number of time steps.](../assets/validation_ice_melting_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the temperature in K against the distance from the middle of the box in km.
The dashed line is the exact solution at the start, and the solid line is the exact solution at the end.
The dots are the cells of Erebus at the end, from the run with $80$ steps.
The orange band is the melting range.
The dots must lie on the solid line.
At the left edge the dots lie up to $1$ K below it, because the box ends there and the exact solution does not.
Panel (b) shows the distance between the front of Erebus and the exact front in m.
The horizontal axis is the number of time steps, and both axes are logarithmic.
The blue dots are rock at rest, and the green squares are rock that moves across the front.
A pass means that the points at $20$ steps lie below the orange line at $0.15$ of a cell.
The blue dot at $40$ steps must lie lower than the blue dot at $20$ steps.
The test also uses the run with $10$ steps at rest for the order in time.
The points at $5$ and $80$ steps, and the other green squares, show the trend only.
At $80$ steps the front of Erebus is $25$ m behind the exact front, which is $0.04$ of a cell.

**Known limit.**
The front has uniform rock and no water flow, so this case does not test the heat that water carries.
The error at many steps does not go to $0$, because the grid has a finite cell size.
In the closed box with uneven porosity, the largest difference between the marker heat and the solver heat is $8.4 \times 10^{-5}$ of the exchanged heat.
With hot rock beside frozen rock, the difference stays below $5 \times 10^{-4}$ in both geometries.
The heat balance in the sphere runs without the relaxation of the markers toward the grid, which counts them [without their length $2r$](../explanations/hydration_and_hydrothermal.md#Heat-of-Fusion-Between-the-Markers-and-the-Grid).

!!! details "Test details"
    - Reference: `front_solution` in `benchmarks/validation_ice_melting.jl`, which does not call `Erebus`.
    - Tolerance of the front: `0.15` of a cell at $20$ and $40$ steps, with moving rock at $20$ steps.
    - Order in time of the front: above `0.7`, from the positions with $10$, $20$ and $40$ steps, which must move forward in this order.
    - Tolerance of the closed box in each step: `1.0e-10` of the exchanged heat against the change of the grid, and `1.0e-3` against the heat of the solve.
    - The same in a plane section with a fixed surface: `1.0e-10` and `0.01` without the relaxation, and `0.05` for both with it.
    - Tolerance of the closed box in the whole run: `0.01` of the decay heat.
    - Tolerance of the 3 time steps: `0.05` K between the highest and the lowest mean temperature.
    - The box of $80$ km is `melting_front(; steps=40, Nx=129, side=80.0e3)`; the test does not run it.
    - The same file tests uneven pores, frozen beside hot rock and rock that stays frozen.
    - One more case is a cell that cools on one side and melts on the other.
    - It also tests a fixed surface temperature, a body in air, a first step with a reaction, and a run that stops and goes on.
    - Test id: testset "Rock keeps the heat of its melting ice" in `test/test_ice_melting_heat.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_ice_melting_heat.jl")'`.

---

## Drying rock in closed pores, and ice that the vents leave

**Why this check exists.**
This check fails if the pressure equation gives drying rock another volume than its minerals and its pores have.
It also fails if a surface vent takes ice out of the rock, or if the ice that melts beside a vent takes no heat.

**What it tests.**
Panel (a) of the figure shows hot hydrated rock that frees its water.
The pores of this rock are closed, so all water stays, and nothing but the reaction can move the rock.
We add up how much the solved velocity of the solid opens the inner cells of the body in each step.
The outer rock dries at another rate than the centre, so we take the mean of the growth and of the freed water over the inner cells.
Panel (b) shows rock with $20$ percent of pore water that starts between $271.5$ K and $276.5$ K.
Strong vents take water from the surface cells in $600$ small steps, until the rock there holds no liquid water.
Then we read how much pore water is left in the marker that lost the most.
This rest is ice, apart from the water of the smallest porosity.
No heat flows between the markers here, so each marker pays for its own ice.

These cases have their own parameters:

| Parameter | Value |
| :--- | :--- |
| Body radius, box side, nodes per side | $7$ km, $20$ km, $11$ |
| Drying rock: start temperature, $X_W$, $\phi$ | $1050$ K, $1$, $0.05$ |
| Drying rock: permeability, compressibility | $10^{-30}$ m$^2$, $0$ |
| Rock with ice: $\phi$, melting range | $0.2$, $273$ to $275$ K |
| Rock with ice: largest volume of water per step | $2$ percent of a cell |
| Heat capacity of the solid and of the pore water | $3.3 \times 10^6$, $1.0 \times 10^6$ J/(m$^3$ K) |

**How we know the right answer.**
The volume of drying rock follows from the volumes of its parts.
$1$ mole of hydrated silicate takes $5.31 \times 10^{-5}$ m$^3$, and it becomes $3.64 \times 10^{-5}$ m$^3$ of dry silicate and $1.80 \times 10^{-5}$ m$^3$ of water.
The rock with its pores therefore grows by $0.13 \times 10^{-5}$ m$^3$, which is $7$ percent of the volume of the freed water.

The ice that stays in drained rock follows from the heat of the rock.
When the vent takes some water, a part of the ice melts, and the rock cools by the heat of fusion.
This goes on until the rock is at $273$ K, where all pore water is ice, or until no ice is left.
The balance of heat and water has an exact solution, which `ice_left` evaluates.

!!! details "The exact solution for the ice in drained rock"
    Let $u$ be the frozen fraction of the pore water, $p$ the pore volume and $i = u p$ the ice volume, both per volume of solid.
    The temperature is $T = T_m + (1 - u)\,\Delta T_{ice}$ with $T_m = 273$ K and $\Delta T_{ice} = 2$ K.
    When the ice melts, the rock gives the heat of fusion:

    $$\rho_\mathrm{ice} L_f\,\mathrm{d}i = (C_s + C_f\,p)\,\mathrm{d}T$$

    Here $\rho_\mathrm{ice} L_f = 3.3355 \times 10^8$ J/m$^3$ is the heat of fusion per volume of pore ice with $\rho_\mathrm{ice} = 1000$ kg/m$^3$, and $C_s$ and $C_f$ in J/(m$^3$ K) are the heat capacities of the solid and of the pore water.
    With $a = \Delta T_{ice} C_f/(\rho_\mathrm{ice} L_f)$ and $b = \Delta T_{ice} C_s/(\rho_\mathrm{ice} L_f)$ this becomes $\mathrm{d}i/\mathrm{d}u = -b - a\,i/u$.
    From the start values $u_0$ and $p_0$ to $u = 1$ the solution is

    $$i_{end} = u_0^{a}\left(u_0 p_0 + \frac{b\,u_0}{1 + a}\right) - \frac{b}{1 + a}$$

    The share of the pore water that stays is $i_{end}/p_0$, or $0$ where this value is negative.

**Why it matters.**
A planetesimal of $50$ km that forms early dries over most of its volume.
Rock that keeps too much space holds too few minerals per cell, and its pores then get water that no mineral has freed.
Ice in the cold shell is the largest store of water that a body can keep.
A vent that takes this ice loses water at a rate that depends on the cell size and not on physics.

```@raw html
<div class="validation-fig-light">
```
![Growth of drying rock with its pores against the freed water, and the share of the pore water that stays as ice after vents drained the rock, against the start temperature.](../assets/validation_rock_and_ice_volume_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Growth of drying rock with its pores against the freed water, and the share of the pore water that stays as ice after vents drained the rock, against the start temperature.](../assets/validation_rock_and_ice_volume_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the growth of the rock with its pores in percent, against the share of the bound water that the rock freed.
The solid line is the exact growth, and the dots are Erebus.
The dots must lie on the solid line.
The dashed line shows the growth for a solid that keeps its density and loses only the mass of the water.
A code with this wrong rule would follow the dashed line, far above the solid line.
Panel (b) shows a share of the pore water at the start in percent, against the temperature at the start in K.
The dashed line is the ice at the start, and the solid line is the ice that stays after the vents took all liquid water.
The dots are the pore water that Erebus leaves in the most drained marker, and they must lie on the solid line.
The orange band is the melting range.
Below $273$ K the vents take nothing, so the dots lie at $100$ percent.
Above $274.85$ K the last ice melts before the rock reaches $273$ K, and only the water of the smallest porosity stays, $0.04$ percent.

**Known limit.**
Closed pores and vents without flow are simple cases on purpose: they do not test water that flows through drying rock.
The vents know how much of the pore water is liquid, but not whether the liquid pores connect to the surface.
The loss of ice as vapour is not in the code; [Ice Stays in the Rock](../explanations/degassing_and_venting.md#Ice-Stays-in-the-Rock) gives its size.

!!! details "Test details"
    - Reference: `closed_rock_growth` and `ice_left` in `benchmarks/validation_rock_and_ice_volume.jl`, which do not call `Erebus`.
    - Tolerance of the growth: `5.0e-3` of the exact value after every step.
    - Tolerance of the ice: `1.0e-3` of the exact value at $273.5$, $274$ and $274.5$ K, and `1.0e-3` K for the temperature at the end.
    - The same file compares the sources of the 2 continuity rows with the volumes of the minerals for $4$ reactions, to `1.0e-11`.
    - It also compares the space that the solved velocity opens with the growth of the markers, to `1.0e-6` with planar flow and `5.0e-3` in a sphere, for each cell.
    - The heat of the rock, the water and the ice of each marker must balance to `1.0e-9` of the heat of fusion of its pore water.
    - The whole body must lose the heat of fusion of its vented water and no other heat, to `1.0e-9`, for 11 cases, without flow and with flow into and out of the vent cell.
      If more ice flows in than the vent takes, the rock must melt the ice of the vented water and no more.
      This balance needs a marker above the lowest temperature that [Ice Stays in the Rock](../explanations/degassing_and_venting.md#Ice-Stays-in-the-Rock) gives.
    - The solved pressure row of a half melted body must lose the rate of the vents, to `1.0e-6`, for both assemblies.
    - A body at $170$ K must lose no water in $5$ steps, and frozen rock beside melted rock must keep all its pore water.
    - Test ids: testsets "Rock that dries in closed pores grows by 7 % of the freed water" for panel (a), "The vents leave the exact amount of ice" for panel (b) and "Heat of the vented water" in `test/test_rock_and_ice_volume.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_and_ice_volume.jl")'`.

---

## What the model leaves out

These simplifications apply to both `Erebus.jl` and `solve_hydrous_sphere` in the cases against the 1-D model:

- Buoyancy-driven hydrothermal convection (`thermal_buoyancy = false`, `hydrothermal.active = false`) and overpressure fluid expulsion (`fluid_overpressure_coupling = false`, $k_{\phi,0} = 10^{-18}$ m$^2$) are off; see [Hydrothermal Convection & Spherical Cell Flow](hydrothermal_flow.md) and [Ice, Hydration & Hydrothermal Flow](../explanations/hydration_and_hydrothermal.md).
- Cold surface venting and lid hydrofracture (`venting.active = false`, `hydrofracture = false`) are off so total water stays inside the body; see [Volatile Solubility & Cold Venting](../explanations/degassing_and_venting.md#Cold-Surface-Venting-and-Cryogenic-Sealing) and unit checks in `test/test_venting_darcy_sink.jl` and `test/test_hydrofracture_venting.jl`.
- Instantaneous formation at $t_{form}$ is used (`accretion.active = false`); progressive growth is checked in [Progressive Accretion & Domain Telescoping](accretion_telescoping.md).
- Bound water in serpentine adopts the constant solid volumetric heat capacity ($3.3 \times 10^6$ J/(m$^3$ K)) rather than liquid water's $4.2 \times 10^6$ J/(m$^3$ K), lowering parcel $V \rho c_p$ by $10$ percent upon hydration in the temperature-form energy equation.
- Reaction rate $\text{DHP}$ is defined per post-reaction volume $V_1 = V_0 / RV$ while multiplying step-start cell volume (`1.5` to `2.4` percent factor), and $\Delta V_{WD}$ uses constant liquid reference density $1000$ kg/m$^3$ even near $773$ K ([Governing equations](../explanations/governing_equations.md)).

---

## All recorded values

```@raw html
<!-- VALIDATION_RECORD_START: ice_hydration -->
```

**Validation record**: `benchmarks/records/ice_hydration.toml` (Source commit `16ffcb13`, config SHA-256 `a633149d2bbf`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `hydrous_r50_t1.15_phi0.35` | Median final temperature of rock markers in the centre bin against the 1-D reference (Nx=65) | 65 | `8.7460e+02` | `8.7446e+02` | `atol=6.00e+00, rtol=0.00e+00` | K | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Relative L2 error of the telemetry peak temperature rise above 170 K over all steps (Nx=65) | 65 | `1.9326e-03` | `0.0000e+00` | `<= 1.00e-02` | dimensionless | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Duration spent on the 273 K pore-ice fusion plateau against the 1-D reference (Nx=65) | 65 | `4.8000e+04` | `4.8000e+04` | `atol=6.00e+03, rtol=0.00e+00` | yr | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Duration spent on the 773 K univariant serpentine dehydration plateau against 1-D (Nx=65) | 65 | `5.1600e+05` | `5.5800e+05` | `atol=6.00e+04, rtol=0.00e+00` | yr | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Radius of the inner dehydrated core (T > 760 K, X_W < 0.25) against 1-D (Nx=65) | 65 | `4.1250e+04` | `4.1812e+04` | `atol=2.34e+03, rtol=0.00e+00` | m | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Outer radius of the hydrated serpentine mantle (X_W > 0.25) against 1-D (Nx=65) | 65 | `4.9375e+04` | `4.9594e+04` | `atol=2.34e+03, rtol=0.00e+00` | m | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Relative stoichiometric 3-D H2O inventory drift under constant marker mass (Nx=65) | 65 | `2.5612e-06` | `0.0000e+00` | `<= 2.50e-04` | dimensionless | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Scaled discrete temperature-plus-ice-enthalpy residual of the final thermal step (Nx=65) | 65 | `2.1453e-04` | `0.0000e+00` | `<= 1.00e-03` | dimensionless | **PASS** |
| `hydrous_r50_t1.15_phi0.35` | Relative cumulative temperature-plus-ice-enthalpy residual of the 1-D spherical reference | 1D | `1.8264e-06` | `0.0000e+00` | `<= 2.00e-03` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: ice_hydration -->
```
