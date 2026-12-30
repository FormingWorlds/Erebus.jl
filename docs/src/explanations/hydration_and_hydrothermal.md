# Ice Fusion, Serpentine Reactions, and Hydrothermal Convection

Accreted water ice buffers early radiogenic warming while it melts near 273 K.
Liquid pore water then hydrates anhydrous olivine and pyroxene into hydrous serpentine minerals and carries heat outward through porous rock by buoyant Darcy flow.
This chapter covers eight hydrous interior and aqueous geochemical processes ([Model Overview](model_overview.md)):
- Conservative pore-ice melting and thermally activated liquid-water viscosity.
- Reversible olivine-serpentine hydration and dehydration reactions.
- Kozeny-Carman porous permeability and Terzaghi pore-pressure consolidation.
- Tensile hydrofracture permeability opening and surface drainage.
- Subgrid Rayleigh-Darcy and open-water hydrothermal heat transport.
- Sub-zero saline-brine freezing-point depression and alkaline pore-fluid pH buffering.
- Equilibrium oxygen, carbon, and magnesium stable-isotope fractionations for post-processing.
- Decoupled aqueous isotope forward trajectories and cumulative per-marker water-rock flux tracking.

Coupled conservation laws appear in [Governing Equations](governing_equations.md), the boiling temperature of water in [Boiling of Pore Water](pore_water_boiling.md), and dry cold pressing and hot sintering (mutually exclusive with liquid pore water) appear in [Porosity: Cold Pressing & Hot Sintering](porosity_sintering.md).

---

## Pore-Ice Melting and Pore-Fluid Rheology

### Conservative Pore-Ice Fusion at 273 K

Melting pore ice buffers early interior temperatures near 273 K by absorbing latent heat over a narrow 2 K phase-change window ([Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
Rather than relying on an explicit heat-capacity spike that a large time step could step past, the thermal solver evaluates the exact step-integrated fusion enthalpy difference on cell centers alongside a positive implicit heat-capacity slope:

$$Q_\mathrm{ice} = -\phi_\mathrm{rock}^n \rho_\mathrm{ice} L_f \frac{f_\mathrm{liq}(T^{n+1}) - f_\mathrm{liq}(T^n)}{\Delta t}$$

Here $Q_\mathrm{ice}$ is the volumetric latent heat sink in $\text{W/m}^3$, $\phi_\mathrm{rock}^n$ is the rock pore volume fraction, $\rho_\mathrm{ice}$ is the pore-ice density in $\text{kg/m}^3$, $L_f$ is the specific latent heat of water-ice fusion in J/kg, and $f_\mathrm{liq}(T) \in [0, 1]$ is the liquid water fraction within the melting ramp.
At 20 % porosity, melting pore ice absorbs $6.67\times 10^7\;\text{J/m}^3$ regardless of time-step size.

!!! details "Melting window parameters and implicit linearization"
    With `thermodynamics.ice_latent_heat = true` (default `true`, skipped under `porosity.model = :henke2012`; [Configuration Schema](../reference/config_schema.md#thermodynamics)), $f_\mathrm{liq}(T) = \mathrm{clamp}((T - T_\mathrm{melt})/\Delta T_\mathrm{ice}, 0, 1)$ over $T_\mathrm{melt} = 273.0\;\text{K}$ (`thermodynamics.tmfluidphase`) and $\Delta T_\mathrm{ice} = 2.0\;\text{K}$ (`thermodynamics.dT_ice`).
    Defaults are `thermodynamics.rho_ice = 1000.0 kg/m^3` (matching liquid water to conserve pore-water mass; set `917.0 kg/m^3` for crystalline ice) and `Lᶠ = 3.3355e5 J/kg`, adding implicit slope $C_\mathrm{ice} = \phi_\mathrm{rock}^n\rho_\mathrm{ice}L_f/\Delta T_\mathrm{ice} \ge 0$ inside or spanning the melting band.

**Where this is checked.** `test/test_energy_balance.jl` and [Ice, Hydration & Dehydration](../validation/ice_hydration.md).

### Heat of Fusion Between the Markers and the Grid

Rock markers carry the temperature from one time step to the next, while the grid solves the heat equation.
The heat of fusion must survive both trips: from the markers to the grid, and back.

A marker stores its temperature only, and its melted fraction follows from this temperature.
This is not enough at a cell that contains frozen and melted rock.
There, the melted fraction at the mean temperature of the cell can differ from the mean melted fraction of its markers.
A transfer of the temperature alone then melts or freezes ice without heat, and it can do so at each step.

The code moves the enthalpy instead, which is the sensible heat plus the heat of fusion.
Divided by the heat capacity of the rock, the enthalpy is a temperature:

$$h = T + \Theta f_\mathrm{liq}(T), \qquad \Theta = \frac{\phi \rho_\mathrm{ice} L_f}{\rho c_p}$$

Here $T$ is the temperature and $h$ is the enthalpy, both in K.
The pore volume fraction is $\phi$, and $\rho c_p$ is the volumetric heat capacity of the rock with its pores in $\text{J/(m}^3\text{ K)}$.
The heat of fusion of all pore ice changes the temperature of the rock by $\Theta$ in K.
At 20 % porosity and the default heat capacities, $\Theta$ is 23.5 K.

Each $h$ belongs to exactly 1 temperature:

$$T(h) = \begin{cases} h & h \le T_\mathrm{melt} \\ T_\mathrm{melt} + (h - T_\mathrm{melt}) \dfrac{\Delta T_\mathrm{ice}}{\Delta T_\mathrm{ice} + \Theta} & T_\mathrm{melt} < h < T_\mathrm{melt} + \Delta T_\mathrm{ice} + \Theta \\ h - \Theta & h \ge T_\mathrm{melt} + \Delta T_\mathrm{ice} + \Theta \end{cases}$$

A time step uses this formula at 2 places:

1. **From the markers to the grid.**
   Each cell centre gets the temperature that belongs to the mean enthalpy of its markers.
   The mean temperature counts each marker with its heat capacity, and the mean melted fraction counts it with its pore volume.
2. **From the grid to the markers.**
   Each marker takes the interpolated change of the temperature and of the melted fraction.
   Its temperature at the end of the step follows from its enthalpy.

A marker near the front can receive heat of fusion although its own ice is already melted.
The formula then turns this heat into sensible heat, so nothing is lost.

A cooling limit acts on the enthalpy in step 2.
The heat of a time step cannot cool a marker below the enthalpy of its coldest cell centre at the end of the step.
A marker that already has a lower enthalpy does not cool at all.
The other rock markers of the same cells give the heat that this limit costs.
Where no other rock marker can give it, the marker keeps the heat.
The rock then holds more heat than the grid gave it.
The function that updates the markers returns this amount, but a run does not write it to its output.

The run stops with an error if the limit or the way back to temperatures changes the heat of the rock without a source:

$$\left|H_\mathrm{after} - H_\mathrm{before} - H_\mathrm{limit}\right| > 10^{-10} H_\mathrm{exch} + H_\mathrm{round}, \qquad H = \sum_m w_m (\rho c_p)_m h_m$$

Here $H$ is the heat of all rock markers $m$, and $w_m$ is the weight of a marker.
In a plane section $w_m = 1$, and $H$ is in $\text{J/m}^3$.
With `geometry.spherical_metric = true` the weight is $w_m = 2 r_m$, twice the distance $r_m$ of the marker from the centre of the body in m, and $H$ is in $\text{J/m}^2$.
The value $H_\mathrm{before}$ holds the relaxation of the markers and the full change of the thermal solve, before the cooling limit acts on the enthalpy.
The value $H_\mathrm{after}$ belongs to the temperatures at the end of the step.
The heat that the limit of the enthalpy left in the markers is $H_\mathrm{limit}$.
The run adds up the change of each marker, because the difference of the 2 totals rounds more.

The run compares the error with the heat that the step moves, not with the heat that the rock holds:

$$H_\mathrm{exch} = \sum_m w_m (\rho c_p)_m \left(\left|h_m^\mathrm{before} - h_m^\mathrm{start}\right| + \left|h_m^\mathrm{limited} - h_m^\mathrm{before}\right|\right), \qquad H_\mathrm{round} = \delta T \sum_m w_m (\rho c_p)_m \left(1 + s_m\right)$$

The enthalpy $h_m^\mathrm{start}$ belongs to the temperature of the marker at the start of the step.
The enthalpy $h_m^\mathrm{before}$ holds the relaxation and the change of the solve.
The enthalpy $h_m^\mathrm{limited}$ follows after the cooling limit, which moves heat between the markers.
The second term allows for rounding, with $\delta T = 10^{-11}\;\text{K}$.
The factor $s_m = \Theta_m/\Delta T_\mathrm{ice}$ accounts for the heat of fusion.
It acts if the marker ends the step in the melting range or within $\delta T$ of one of its 2 limits.
Rounding can move a temperature from just inside the range to just outside it.
This small change holds much more heat than in rock without ice.
Otherwise $s_m = 0$.

This limit still hides a small loss.
In a plane section, a body of 50 km radius covers about 1641 cells on a grid with 65 nodes over 140 km.
Assume equal heat capacities and a step of 1 K outside the melting range.
The limit then allows a loss of about $1.8 \times 10^{-7}\;\text{K}$ in 1 cell.
After $10^5$ such steps the cell can miss 0.02 K.
The check covers this last part of the step only, not the relaxation of the markers or the way from the markers to the grid.

!!! details "Functions, first step and fixed surface"
    - `balance_ice_enthalpy_of_nodes!` does step 1 at the end of `interpolate_markers_to_grid!`.
    - `_give_ice_heat_to_markers!` does step 2 at the end of `diffuse_and_update_markers!`.
    - Both use `compute_ice_enthalpy_temperature` for $T(h)$.
    - Cell centres with a fixed temperature (`thermodynamics.surface_temperature = :fixed`) keep it.
    - In the first step of a run the markers take the temperature and the melted fraction of the grid, not their change.
      `_first_ice_temperatures` finds their temperature with the porosity at the start of the step, as the solve does.
    - Runs with `thermodynamics.ice_latent_heat = false` or `porosity.model = :henke2012` skip both steps.
    - Step 1 weights the markers as the other means of a cell centre, also in a sphere.
    - In a sphere, the cooling limit in step 2 counts each marker with the weight $w_m = 2 r_m$, as the check of the heat does.

**Known limit.** Water that flows or enters the rock takes no heat of fusion along.
Only the water that a surface vent takes does ([Ice Stays in the Rock](degassing_and_venting.md#Ice-Stays-in-the-Rock)).
The hydration reaction uses the temperature of the grid, so a marker can take up water while its own ice still melts.
The [relaxation of the markers](discretization_numerics.md#Subgrid-Thermal-and-Viscoelastic-Stress-Relaxation) toward the grid counts them without $2r$, so it conserves the heat of a plane section only.

The markers of a cell take the heat of the thermal solve only on average.
The solve gives each cell the heat of its full volume, while the markers in the cell have random places.
In a closed box of 32 by 32 cells, the heat of all markers differs from the heat of the solve by up to 0.01 % of the exchanged heat in 1 step.
With hot rock beside frozen rock, or in a sphere, the difference is up to 0.05 %.

A cell at the surface of the body holds rock and sticky air, and step 1 gives both the same temperature.
A part of the heat of fusion of this rock then warms the air.
In a body of 50 km radius with 65 nodes, this part is 0.12 % of the heat of the $^{26}$Al decay until 2.5 Myr.
The comparison run omits the enthalpy balance only in cells with both rock and air.
With the balance, the mean temperature is about 0.1 K lower at 2.2 Myr and 1.0 K lower at 2.5 Myr.
In 3 pairs of runs to 2.5 Myr, the peak temperatures differ by up to 0.21 K.
In 1 pair that runs to 2.77 Myr, the largest difference in mean temperature is 1.62 K.
With `thermodynamics.surface_temperature = :fixed`, a cell at the surface holds the heat of its rock only.
The relaxation then moves heat between the markers and the cells with the fixed temperature, and the solve does not count this heat.
In the test with warm rock beside a surface at 170 K, we compare the heat gain of the markers with 2 estimates.
Each comparison leaves out the heat that the cooling limit kept in the markers.
Each difference is a share of the exchanged heat: the sum of the absolute heat changes of all cells in the solve of 1 step.
First we distribute the change in grid enthalpy among the markers with their interpolation weights.
In 3 steps of 4000 yr the difference stays below 3.0 % in a plane and below 4.0 % in a sphere.
When we use the heat of the thermal solve itself, the difference stays below 3.0 % in both cases.
Without the relaxation, the first difference is only rounding.
The second then stays below 1.0 % in a plane and below 3.0 % in a sphere.
These limits hold for the marker positions of the test.
In 11 other random layouts the second difference reaches 3.3 % with the relaxation, and 1.01 % in a plane without it.

**Where this is checked.** `test/test_ice_melting_heat.jl` and [Ice, Hydration & Dehydration](../validation/ice_hydration.md#Melting-front-and-heat-balance-of-rock-with-pore-ice).

### Ice and Water in the Pores with Measured Heat Values

Ice and water conduct heat 10 to 110 times worse than the constant that the code uses by default, and they store up to 5 times more heat.
A body with icy pores therefore keeps its heat longer than the default values show.
The option `thermodynamics.pore_properties` chooses between the two:

- `"constant"` (default) takes `materials.kfluidm` and `materials.rhocpfluidm`, which are 50 W/(m K) and $10^6\;\text{J/(m}^3\text{ K)}$ for both ice and water.
- `"temperature"` takes measured values that change with the temperature, for the conductivity and the heat capacity together.

**Ice.**
The conductivity of ice falls with the temperature, and its heat capacity rises:

$$k_\mathrm{ice} = \frac{612}{T}, \qquad c_\mathrm{ice} = 185 + 7.037\,T$$

Here $T$ is the temperature in K, $k_\mathrm{ice}$ is the conductivity in W/(m K) and $c_\mathrm{ice}$ is the heat capacity in J/(kg K).
The conductivity is the fit of [Carnahan et al. (2021)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) to the data that [Wolfenbarger et al. (2021)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) collected.
These data scatter by about 10 %.
The heat capacity stays within 2 % of the international standard [(IAPWS, 2009)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) from 130 to 273 K.

**Water.**
The values of water come from tables for liquid water at its boiling pressure ([IAPWS, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [IAPWS, 2018](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
The conductivity is 0.61 W/(m K) at 300 K, 0.68 at 400 K and 0.51 at 600 K.
The heat capacity rises from 4181 J/(kg K) at 300 K to 5233 at 550 K.
Outside of the tables the last value is held: below 273.16 K for both, above 620 K for the conductivity and above 550 K for the heat capacity.

**Rock that melts.**
In the melting range the pores hold ice and water side by side.
The melted fraction $f_\mathrm{liq}$ of the heat of fusion then mixes both values by volume:

$$C_\mathrm{pore}(T) = (1 - f_\mathrm{liq})\,\rho_\mathrm{ice}\,c_\mathrm{ice} + f_\mathrm{liq}\,\rho_\mathrm{water}\,c_\mathrm{water}$$

Here $C_\mathrm{pore}$ is the heat capacity per volume of pores in $\text{J/(m}^3\text{ K)}$, and $\rho_\mathrm{ice}$ and $\rho_\mathrm{water}$ are the masses of ice and water per volume of pores in $\text{kg/m}^3$.
The conductivity follows the same rule.
Salt moves the melting range, and the water of a brine below 273.16 K has the values of water at 273.16 K.
The heat of fusion is not a part of $C_\mathrm{pore}$; the [solve adds it as before](#Conservative-Pore-Ice-Fusion-at-273-K).

**Heat between 2 temperatures.**
A heat capacity that changes with the temperature must not be multiplied with a difference of temperatures.
The heat that the pores take up from $T_1$ to $T_2$ is an integral:

$$h(T_1, T_2) = \int_{T_1}^{T_2} C_\mathrm{pore}(T)\,\mathrm{d}T$$

Here $h$ is in $\text{J/m}^3$ of pores.
The heat capacity is a polynomial between 2 points of the tables, so the code has the exact integral.
Each part of the code that turns a temperature into heat takes this same function.
Rock that warms and cools again therefore comes back to the temperature at which it started.

!!! details "Where the heat function acts"
    - **Markers to grid**: a cell centre takes the temperature that belongs to the mean heat of its markers.
      The enthalpy of [the section above](#Heat-of-Fusion-Between-the-Markers-and-the-Grid) then holds $h$ in place of the sensible heat of the pores.
    - **Thermal solve**: the solve starts with $C_\mathrm{pore}$ at the start of the step.
      Each pass adds the difference between $h$ and this first estimate, as for the heat of fusion.
      The passes end when the heat that is still missing would change the temperature by less than `reaction.tkerrmax`.
      Each node then takes the temperature that belongs to the heat it received, so this small error does not add up over many steps.
      If this last change breaks the limit `time.DTmax`, the step starts again with a smaller length.
    - **Flowing water**: water that flows from a cell at $T_1$ into a cell at $T_2$ brings $h(T_2, T_1)$.
      The limit of the time step takes the same value, so a cell never passes the temperature of the water that flows in.
      A cell can store less heat per kelvin at the temperature of the inflow than at its own, and the limit counts this.
    - **Relaxation of the markers and cooling limit**: both move heat, not temperature.
    - **Grid to markers, the first step and vented water**: the temperature of a marker follows from its heat.
    - The functions are `pore_heat`, `mean_pore_heat_capacity`, `pore_enthalpy` and `pore_enthalpy_temperature` in `src/physics/materials_metric.jl`.

**Known limits.**
The code counts 1000 kg of water per $\text{m}^3$ of pores at each temperature, but hot water is lighter.
Its heat per volume is then too high: by 7 % at 400 K, 20 % at 500 K and 32 % at 550 K.
Brine with 20 % of salt has about 18 % less heat capacity than the fresh water of the tables.
With `thermodynamics.ice_latent_heat = false`, the pores change from the values of ice to those of water over the width `thermodynamics.dT_ice`, while the water of the rock counts as liquid at once.
Steam conducts and stores less heat than the values that the code holds above 620 K, so the option does not describe pores that boiled dry.
The closure for [convection below the grid scale](#Subgrid-Hydrothermal-Convection) keeps its own heat capacity, `hydrothermal.cp_fluid`.
The heat of impacts does not take part: accreted rock arrives with the temperature that `accretion.cp_rock` gives, which leaves out the pores and the melting of their ice.
Accreted rock is then too warm, and the error grows with the size of the body.
For rock that starts at 170 K with a porosity of 0.35 and `accretion.h_impact = 0.5`, it is 0.2 K at a radius of 100 km, 2.5 K at 300 km, 9 K at 500 km and 140 K at 1000 km.
Fast impacts do the same: a body of 50 km is too warm by 0.6 K at an approach speed of 200 m/s and by 2.7 K at 400 m/s.
The option excludes `porosity.model = :henke2012`, whose pores hold no water.
It also needs the same mass of ice and water in a pore, `thermodynamics.rho_ice` equal to `materials.rhofluidm`, as the defaults have it.

**Where this is checked.** `test/test_pore_heat.jl` and [Ice and Water in the Pores](../validation/pore_heat.md).

### Temperature-Dependent Pore-Water Viscosity and Thermal Buoyancy

Below 273 K (or below the saline-brine liquidus when `thermodynamics.brine_freezing_active = true`; see [Saline-Brine Freezing-Point Depression](#Saline-Brine-Freezing-Point-Depression-and-Alkaline-Pore-Fluids)), frozen pore ice is assigned a high solid-like viscosity ($10^{12}\;\text{Pa}\cdot\text{s}$) that shuts off Darcy percolation.
Once melted above 273 K, liquid water thins exponentially with temperature under an Arrhenius activation law ([Hubmann, 2022](../reference/bibliography.md#Primary-References)) while thermal expansion lowers water density, driving buoyant hydrothermal plumes ([Young et al., 1999](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Travis and Schubert, 2005](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)):

$$\eta_f(T) = \mathrm{clamp}\!\left(\eta_{f0}\exp\!\left[\frac{E_a}{R_{\mathrm{gas}}}\left(\frac{1}{T} - \frac{1}{T_0}\right)\right],\,\eta_{\min},\,\eta_{\max}\right)$$

Here $\eta_{f0}$ is reference water viscosity at $T_0 = 293.15\;\text{K}$ ($10^{-3}\;\text{Pa}\cdot\text{s}$), $E_a$ is the viscous activation energy (15 kJ/mol), and $R_\mathrm{gas}$ is the universal gas constant.
Under this Arrhenius law, warming pore water from 293 K to 600 K increases its hydraulic mobility about 23-fold.

!!! details "Viscosity clamps, NIST accuracy bounds, and thermal fluid buoyancy"
    In `compute_fluid_viscosity`, sticky-air markers (`tm >= 3`) return `eta_air = 1e-3 Pa s`, subfreezing rock markers (`tm < 3`, $T \le T_{\mathrm{melt}}$) return `materials.etafluidm[tm]` ($10^{12}\;\text{Pa}\cdot\text{s}$), `:constant` mode returns $\eta_{f0}$, and default `thermodynamics.fluid_viscosity_mode = :arrhenius` clamps within $[\eta_{\min}, \eta_{\max}] = [10^{-5}, 10^{12}]\;\text{Pa}\cdot\text{s}$ (`test/test_physics.jl`).
    Mobility $\eta_{f0}/\eta_f(T)$ reaches $5\times$ at 400 K, $23\times$ at 600 K, and $29\times$ at 647 K (tracking sub-boiling IAPWS/NIST water within 13 %, underestimating 470 to 570 K viscosity by 29 % to 43 %, and hitting the $100\times$ floor near 1165 K in `scripts/generate_viscosity_benchmark.py`).
    Fluid buoyancy (`compute_rhofluid`) evaluates $\rho_f(T) = \rho_{f0}\max(0.1, 1 - \alpha_f(T - T_\mathrm{melt}))$.

**Where this is checked.** `test/test_physics.jl` and [Hydrothermal Convection & Spherical Cell Flow](../validation/hydrothermal_flow.md).

---

## Reversible Serpentine Hydration and Dehydration

### Phase Equilibrium, Clapeyron Slope, and Pore-Water Ceiling

Liquid water reacts with dry silicate to form serpentine and release heat.
When serpentine breaks down, the reaction absorbs heat and returns water to the pores.
The default `univariant` law puts the transition near 667 K at low pore pressure.

The enthalpy change $\Delta H_{WD}$ (J/mol) and entropy change $\Delta S_{WD}$ (J/(mol K)) set the temperature at zero pressure.
The pore pressure $P_f$ (Pa) acts on the reaction volume $\Delta V_{WD}$ (m³/mol).
The equilibrium temperature $T_\mathrm{dehyd}$ (K) follows from this balance.

$$T_\mathrm{dehyd}(P_f) = \frac{\Delta H_{WD} + P_f\Delta V_{WD}}{\Delta S_{WD}}$$

!!! details "Molar volume ceiling and univariant versus solid-solution equilibrium modes"
    Forward hydration ($\mathrm{D_{sil}} + \mathrm{H_2O} \to \mathrm{W_{sil}}$) requires $T > T_{\mathrm{melt}} + \Delta T_{\mathrm{ice}}$ when `ice_latent_heat = true` ($T_{\mathrm{melt}}$ otherwise) and caps wet silicate molar fraction $X_W^s \in [0, 1]$ at $X_{W,\max}^s = [(X_{\mathrm{H_2O}}^t/X_D^t)V_{\mathrm{H_2O}} - \xi_{\min} V_D^s]/[V_{\mathrm{H_2O}} + \xi_{\min}(V_W^s - V_D^s)]$ using the smallest porosity $\phi_{\min}$ (`poroelasticity.phimin`; $\xi_{\min} = \phi_{\min}/[1 - \phi_{\min}]$) and densities $\rho_D^s = 3300$, $\rho_W^s = 2600$, and $\rho_f^0 = 1000\;\text{kg/m}^3$.

    Defaults `reaction.delta_H = 40000.0 J/mol` (`40 kJ/mol` schematic wet-to-dry silicate dehydration enthalpy; [Gerya, 2019](../reference/bibliography.md#Primary-References), Chapter 16), `reaction.delta_S = 60 J/(mol K)` ($T_\mathrm{dehyd}(0) \approx 667\;\text{K}$), and $\Delta V_{WD} = +1.296\times 10^{-6}\;\text{m}^3/\text{mol}$ give Clapeyron slope $+2.2\times 10^{-8}\;\text{K/Pa}$.
    Equilibrium $X_{W,\mathrm{eq}}^s = [1 + \exp(-\Delta G_{WD}^\circ/[R_\mathrm{gas}T])]^{-1}$ uses default `reaction.equilibrium_mode = :univariant` with $\Delta G_{WD}^\circ = 4 R_\mathrm{gas}T(T_\mathrm{dehyd}(P_f) - T)/\Delta T_\mathrm{dehyd}$ (`dT_dehydration = 10.0 K`) or `:solid_solution` with $\Delta G_{WD}^\circ = \Delta H_{WD} - T\Delta S_{WD} + P_f\Delta V_{WD}$.

**Where this is checked.** `test/test_reaction_pathways.jl` and [Ice, Hydration & Dehydration](../validation/ice_hydration.md).

### Breakdown of lizardite at rock pressure

In a small body, serpentine can release water well below 667 K.
The `mineral_data` option uses lizardite, a form of serpentine that contains no aluminium in this calculation.
At 1 MPa, half of the silicate is wet at equilibrium at 570.6 K if the pores supply enough water.

The weight of the material above a marker sets the pressure in this model.
The pore pressure from the flow calculation can fall below zero when hydration consumes water.
It still enters the mechanics.

For a marker at radius $r$ (m), the code adds the overburden to the surface pressure $P_s$ (Pa).
The integral extends to the outer radius $R$ (m) of the rock.

$$P(r) = P_s + \int_r^R \rho(u) g(u)\,\mathrm{d}u$$

Here $u$ is radius (m), $\rho$ is total density (kg/m³) and $g$ is gravitational acceleration (m/s²).
The spherical shells include the mass of silicate, metal, ice and water.
Even with two-dimensional gravity for flow, the reaction uses spherical gravity.
Each step attempt uses one pressure profile for all its iterations.

The pressure test compares the weight above the centre and half radius with the analytical result for two spheres.
Both have a radius of 50 km and a mantle density of 3000 kg/m³.
One has uniform density.
The other has a core of radius 25 km and density 7000 kg/m³.
At the centre of the layered sphere, a 0.1% pressure increase raises the breakdown temperature by about 0.04 K.

!!! details "Why a finer grid can give a larger pressure error"
    The test puts the centre of each sphere at 4 positions relative to the markers.
    It uses the centre of a square between markers, the midpoints of two adjacent edges and their common corner.
    At each radius the largest absolute relative error across these positions must decrease from 65 to 129 nodes per side.
    At 129 nodes the error at every position must stay below 0.01 (1%) for the uniform sphere and 0.02 (2%) for the layered sphere.

    For the layered sphere, the central error grows at 3 positions because refinement changes which markers lie in each layer.
    At the centre of the square the error changes sign, from $-0.0470$% to $+0.0472$%.
    At both edge midpoints its magnitude grows from 0.019% to 0.032%.
    Only the corner improves, from 0.123% to 0.070%, and it sets the largest error on both grids.

    A separate calculation shifts the centre at random within one marker spacing in each direction.
    The table gives the root mean square (RMS) and signed mean of the relative pressure error in percent for the layered sphere.
    The error compares the pressure above the surface value with the weight of the overlying material.
    A positive error means too much pressure.

    | Nodes per side | Positions | RMS at centre | RMS at half radius | Mean at centre | Mean at half radius |
    |---:|---:|---:|---:|---:|---:|
    | 33 | 40 | 0.163167 | 0.060112 | +0.054095 | +0.003215 |
    | 65 | 40 | 0.034457 | 0.025621 | +0.015240 | -0.005333 |
    | 129 | 40 | 0.011607 | 0.008686 | +0.001329 | +0.000871 |
    | 257 | 40 | 0.004950 | 0.001855 | +0.001155 | -0.000034 |
    | 513 | 16 | 0.000845 | 0.001407 | +0.000006 | -0.000149 |

    Both RMS errors fall as the grid gets finer.
    The signed means approach zero, although the mean at half radius can change sign.
    The first 4 grids use the same 40 shifts and the finest grid uses the first 16.
    These shifts come from NumPy's `default_rng(1).random((40, 2))`.

!!! details "How the mineral table sets the equilibrium"
    The reaction releases 9 moles of water for every 5 moles of lizardite.

    $$5\,\mathrm{lizardite} \rightleftharpoons 6\,\mathrm{forsterite} + \mathrm{talc} + 9\,\mathrm{H_2O}$$

    At each pressure the tabulated temperature makes the Gibbs energy change of this reaction zero.
    The solids use data set ds62 of [Holland and Powell (2011)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) and constant molar volumes.
    The water fugacity, which sets the chemical potential of water, comes from IAPWS-95 ([IAPWS, 2018](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
    The 35 temperatures span 1 kPa to 100 MPa.
    The code interpolates linearly in the logarithm of pressure and holds each end value beyond the table.
    Pressure already enters the table, so the code adds no second pressure term.

    Both reaction directions use the same equilibrium temperature $T_e$ (K) and width $w$ (`dT_dehydration`, 10 K by default).
    At temperature $T$ (K), the wet fraction at equilibrium before the water supply limits it is

    $$X_{W,\mathrm{eq}}^s = \frac{1}{1+\exp[4(T-T_e)/w]}.$$

    The exponent is limited to the range from $-500$ to $500$.
    The entropy parameter `delta_S` does not enter this law.

**Limits of the mineral data.**
Lizardite is metastable with respect to antigorite in these data at breakdown.
We know of no reversed experiment on pure magnesium lizardite between 0.1 and 20 MPa.
A reversed experiment approaches equilibrium from both sides of the reaction.
At 200 MPa, lizardite with aluminium breaks down about 60 to 130 K above the magnesium calculation ([Caruso and Chernosky, 1979](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
This comparison uses the full calculation beyond the table.
Rock with aluminium in its serpentine can therefore keep its water to a higher temperature than the magnesium curve gives.
The size of this difference below 100 MPa is not measured.

**Limits of the liquid approximation.**
At 1 MPa the water from breakdown is steam at equilibrium.
The calculated reaction enthalpy is about 79 kJ per mole of water there.
The [liquid example](../reference/config_schema.md#reaction) removes 40 kJ/mol, about 39 kJ/mol too little, and produces no steam pressure.
At 500 K and 5 MPa, liquid water has a density of about 834 kg/m³ ([IAPWS, 2018](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
With the same specific heat, the fixed density of 1000 kg/m³ gives about 20% too much heat capacity per unit volume.

**Where this is checked.** See the [breakdown and reaction tests](../validation/serpentine.md), the [pressure inside a sphere](../validation/serpentine.md#Pressure-at-the-centre-and-half-radius) and the [water of a closed body](../validation/serpentine.md#Water-that-a-closed-body-loses-and-binds-again).
`test/test_serpentine.jl` also checks the curve, reaction heat and water release on heating and cooling.

### Kinetic Relaxation Modes and Coupled Enthalpy-Volume Rates

During each outer thermochemical pass, marker hydration fractions relax toward equilibrium over a temperature-dependent kinetic timescale ([Bland and Travis, 2017](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Travis et al., 2018](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
Converting dense anhydrous olivine ($3300\;\text{kg/m}^3$) and pore water into lower-density serpentine ($2600\;\text{kg/m}^3$) exchanges mass between solid grains and pore fluid while releasing or absorbing reaction enthalpy:

$$\mathrm{DHP} = -\Gamma_\mathrm{mass}\frac{\Delta H_{WD}}{M_{\mathrm{H_2O}}}$$

Here $\Gamma_\mathrm{mass}$ is the net solid mass-loss rate into released pore water in $\text{kg/(m}^3\cdot\text{s)}$ (negative during exothermic hydration, positive during endothermic dehydration), $M_{\mathrm{H_2O}}$ is the molar mass of water, and $\mathrm{DHP}$ is the volumetric thermal source in $\text{W/m}^3$.
For the mineral law, $\Delta H_{WD}$ in this heat source is `delta_H_liquid` when the file gives it and `delta_H` otherwise.
With `reaction.fluid_overpressure_coupling = true`, the released water also enters the fluid continuity equation and can raise the pore pressure.
Each marker puts the released water into its own pores in the reaction step, and the flow then moves this pore water ([Pore Water of the Rock Markers](governing_equations.md#Pore-Water-of-the-Rock-Markers-and-the-Water-Budget)).

!!! details "Kinetic mode indices, continuity source coupling, and reaction step bound"
    Settings `reaction.hydration_mode` (default `1`, Gaussian) and `reaction.dehydration_mode` (default `2`, pseudo-Arrhenius) select kinetic timescales alongside mode `3` (Arrhenius) and mode `9` (constant `1e10 s` / `1e8 s`; [Configuration Schema](../reference/config_schema.md#reaction)).
    The rate laws need a hydrated fraction from $10^{-4}$ to $1 - 10^{-4}$, so a dry marker jumps to $10^{-4}$ in the first step of its reaction; this happens 1 time per marker and warms the rock by 0.03 K.
    From bulk density ratio $RV = \rho_{\mathrm{bulk},1}/\rho_{\mathrm{bulk},0}$ over step $\Delta t$, $\Gamma_\mathrm{mass} = [\rho_0^s(1 - \phi_0)RV - \rho_1^s(1 - \phi_1)]/\Delta t$ and fluid release rate $\mathrm{DQPF} = +\Gamma_\mathrm{mass}/\rho_f^0$ bound the adaptive reaction step $\Delta t_\mathrm{rxn} = c_\mathrm{rxn}\Delta\phi_{\max}/\max|\mathrm{DQPF}|$ (`cfl_reaction = 0.5`, `dphi_reaction_max = 0.01`).
    The value of `dphi_reaction_max` changes the amount of bound water when the reaction sets the time step.
    In a body of 50 km radius with $33$ nodes and without vents, a limit of $0.0025$ in place of $0.01$ lowers the share of the rock that holds bound water by $0.014$ at $10$ Myr, from $0.547$ to $0.533$.
    If this error is proportional to the limit, a limit near zero lowers the share by about $0.019$; this extrapolation is not tested.
    The highest rock temperature falls by $2.5$ K, and the run needs $1.9$ times as many steps.
    We accept a change of the share of at most $0.02$, so the value at $10$ Myr is close to this limit.
    This is 1 body on 1 grid; other bodies and finer grids are not measured.
    With $V_{s,0}$ and $V_{s,1}$ as the volumes of the solid in $\text{m}^3$ per mole of silicate before and after the reaction, the volume change of the minerals is $(1 - \phi_1)(1 - V_{s,0}/V_{s,1})/\Delta t$.
    With `reaction.fluid_overpressure_coupling = true` (default), solid continuity receives this change as $\mathrm{DMP}$, and Darcy continuity receives $\mathrm{DQPF}$ (when `false`, `DMP = (1 - RV)/\Delta t` and Darcy omits `DQPF`, with 4-variable and 6-variable dehydration pore pressures agreeing to `1.0e-8` in `test/test_dehydration_darcy_coupling.jl`), converging outer passes to `reaction.tkerrmax = 1e-3 K`.

**Where this is checked.** `test/test_reaction_pathways.jl`, `test/test_stefan_benchmark.jl`, and [Ice, Hydration & Dehydration](../validation/ice_hydration.md).

---

## Permeability, Consolidation, and Hydrofracturing

### Kozeny-Carman Permeability and Terzaghi Consolidation

Porous rock permeability increases with the cube of porosity under the Kozeny-Carman relation, allowing interconnected pore networks to drain orders of magnitude faster than compacted low-porosity rock ([Carman, 1937](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)):

$$k(\phi) = k_{\phi 0}\left(\frac{\phi}{\phi_0}\right)^3\left(\frac{1 - \phi_0}{1 - \phi}\right)^2$$

Here $k(\phi)$ is rock permeability in $\text{m}^2$, $\phi \in [0, 1)$ is porosity, and $k_{\phi 0}$ is the reference permeability at $\phi_0 = 0.20$.
Coupling this Darcy permeability to elastic pore and grain compressibility reproduces classical Terzaghi pore-pressure diffusion across saturated porous shells ([Terzaghi, 1925](../reference/bibliography.md#Primary-References); [Wang, 2000](../reference/bibliography.md#Primary-References)).

!!! details "Domain bounds and Terzaghi consolidation diffusivity"
    Function `kphi` throws `DomainError` for $\phi < 0$ or $\phi \ge 1$ (`materials.kphim0` $= k_{\phi 0}$).
    With drained compressibility $\beta_d$, Biot-Willis coefficient $K_\mathrm{BW}$, Skempton coefficient $B$, and specific storage $S = \beta_d K_\mathrm{BW}/B$, 1-D pore-pressure relaxation satisfies $\partial_t P_f = c_v\partial_{yy} P_f$ with diffusivity $c_v = k(\phi)/(\eta_f S)$ (matching the analytical Fourier series to 3.5 % pointwise error in `test/test_numerics.jl`).

**Where this is checked.** `test/test_physics.jl`, `test/test_numerics.jl`, and [Spherical Pressure Diffusion](../validation/spherical_pressure_diffusion.md).

### Tensile Hydrofracture Regularization and Surface Venting

What happens when rapid serpentine dehydration or thermal pressurization drives fluid pressure past the confining rock stress plus tensile rock strength?
Once tensile fluid overpressure exceeds the rock tensile strength, tensile hydrofractures open and boost local Darcy permeability up to a fracture ceiling, draining overpressured water rapidly toward outer low-pressure layers and surface vents.
Smooth onset ramping and per-component adaptive sign-flip relaxation in log-resistance space keep fracture opening stable during coupled nonlinear passes ([Nonlinear Iterations and Timestep Control](nonlinear_iterations.md#Anderson-Acceleration-of-the-Plastic-Loop); [Volatile Solubility & Cold Venting](degassing_and_venting.md)).

!!! details "Quadratic onset ramp, fracture permeability ceiling, and relaxation modes"
    With `poroelasticity.hydrofracture = true` (default `false`; basic-node `grids.TEN` from `materials.tenssolidm = 6e7 Pa`, $10^7\;\text{Pa}$ fallback), normalized tensile excess $x = (-(P_t - P_f) - \sigma_t)/\sigma_t$ and `ramp_width` $= \delta \in [0, 1]$ (default `0.0`, tested at $\delta = 0.05$ in `test/test_hydrofracture_stability.jl`) evaluate $s(x;\delta) = 0$ for $x \le 0$, $x^2/(2\delta)$ on $(0,\delta)$, and $x - \delta/2$ for $x \ge \delta$ (`hydrofracture_overpressure_ramp`).
    Effective permeability $k_\phi^{\mathrm{eff}} = \min(\max(k_\phi[1 + \kappa_{\mathrm{frac}} s(x;\delta)^\gamma], k_\phi), \max(k_\phi, k_{\max}))$ uses `kappa_frac = 1e3`, `gamma_frac = 1.0`, and `k_frac_max = 1e-9 m^2` (resistance floor `rx_floor_prefactor / k_frac_max`, default `1e4 Pa s/m^2`).
    With $\gamma = 1$ and $\delta \ge 2/\kappa_{\mathrm{frac}}$ (`0.002` at default $\kappa_{\mathrm{frac}} = 10^3$), the unclipped log-resistance derivative $\lvert d\ln r/dx\rvert$ peaks inside the quadratic ramp at $\sqrt{\kappa_{\mathrm{frac}}/(2\delta)}$ near $x = \sqrt{2\delta/\kappa_{\mathrm{frac}}}$ (and at $\kappa_{\mathrm{frac}}/(1 + \kappa_{\mathrm{frac}}\delta/2)$ at $x = \delta$ for $0 \le \delta < 2/\kappa_{\mathrm{frac}}$), so positive `ramp_width` reduces onset stiffness without altering the permeability ceiling $k_{\max}$.
    When `solver.anderson_depth > 0`, `poroelasticity.theta_frac = 1.0`, and pore water is active, the inner plastic loop updates viscosities and face resistances in log space via per-component adaptive sign-flip trust-radius relaxation with within-step warm-starting across outer thermochemical iterations; setting `theta_frac < 1.0` disables this coupled loop and selects linear face-resistance under-relaxation $r^{(k)} = \theta r_\mathrm{target}^{(k)} + (1 - \theta)r^{(k-1)}$ inside plain Picard passes.

**Where this is checked.** `test/test_hydrofracture_stability.jl`, `test/test_hydrofracture_venting.jl`, and `test/test_dehydration_darcy_coupling.jl`.

---

## Subgrid Hydrothermal Convection

### Porous Rayleigh-Darcy and Open-Water Nusselt Scaling

Kilometer-scale grid cells cannot directly resolve narrow hydrothermal plumes inside fine fractures or high-porosity slurries.
When subgrid hydrothermal convection is enabled, rock thermal conductivity scales up by an effective Nusselt number $Nu$ once local buoyancy exceeds the critical onset threshold ([Horton and Rogers, 1945](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Lapwood, 1948](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Elder, 1967](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Turcotte and Schubert, 2014](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)):

$$Nu_\mathrm{porous} = 1 + c_\mathrm{porous}\left(\frac{Ra_m}{4\pi^2} - 1\right), \qquad Nu_\mathrm{free} = \max\!\left(1,\,c_\mathrm{free}\,Ra^{1/3}\right)$$

Here $Nu$ is the dimensionless ratio of total to conductive heat flux, $Ra_m$ is the porous Rayleigh-Darcy number, $Ra$ is the open-water Rayleigh number, and $c_\mathrm{porous} = 1.0$ and $c_\mathrm{free} = 0.088$ are empirical prefactors.
At low porosities below 30 %, heat transport follows linear porous Rayleigh-Darcy scaling ($Nu_\mathrm{porous}$ above $Ra_m = 4\pi^2 \approx 39.5$).
At high porosities above 70 %, slurries and subsurface oceans follow turbulent $Ra^{1/3}$ boundary-layer scaling ($Nu_\mathrm{free}$ above $Ra = 1100$; [Kraichnan, 1962](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Howard, 1966](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)), with a smooth logarithmic blend connecting the two regimes over intermediate porosities.

### Radial Gravity, Cell-Peclet Damping, and Marker Memory

Five safeguards prevent double counting or numerical oscillation when subgrid hydrothermal conductivity runs alongside the resolved 2-D Darcy flow solver:
1. **Smooth radial gravity** drops linearly to zero at the planetesimal center so Rayleigh numbers vanish smoothly at $r = 0$.
2. **Dynamic aquifer depth** measures the permeable shell thickness above any segregated metallic core.
3. **Near-surface thermal ramping** turns off convective enhancement smoothly as rock temperatures approach the cold surface reference temperature.
4. **Cell-Peclet damping** suppresses the subgrid Nusselt boost wherever the grid already resolves strong Darcy fluid advection directly.
5. **Dedicated marker conductivity memory** under-relaxes hydrothermal conductivity from step to step in its own marker field so high-temperature magma-ocean turbulence never affects the low-temperature hydrothermal state.

!!! details "Rayleigh definitions, smoothstep blend, and `[hydrothermal]` parameters"
    With `hydrothermal.active = true` (default `false`; `rho_fluid_ref = 1000 kg/m^3`, `alpha_fluid = 2e-4 K^-1`, `T_surface_ref = 273.15 K`, `cp_fluid = 4184 J/(kg K)`, `k_fluid_ref = 0.6 W/(m K)`, `mu_fluid_ref = 1e-3 Pa s`, `c_porous = 1.0`, `c_free = 0.088`), $Ra_m = \rho_f^2 c_{p,f} g\alpha_f K\Delta T H/(\mu_f k_\mathrm{cond})$ and $Ra = \rho_f^2 c_{p,f} g\alpha_f\Delta T H^3/(\mu_f k_{f,\mathrm{ref}})$ blend logarithmically via $w_\phi = \xi^2(3 - 2\xi)$ over $\phi \in [0.30, 0.70]$.

    Regularizations use radial gravity $g(r) = g_\mathrm{surf}(r/R_\mathrm{planet})$ inside the body (`dynamic_gravity = true`, fallback `gravity = 0.5 m/s^2`), aquifer thickness $H_\mathrm{eff} = \mathrm{clamp}(R_\mathrm{planet} - r_\mathrm{core}, 100, 10000)\;\text{m}$ (`dynamic_layer_depth = true`), quadratic ramp $w_{T,\mathrm{hyd}} = \mathrm{clamp}(\Delta T/5.0, 0, 1)^2$ (`dT_min = 5.0 K`, conductivity bounds `[1e-3, 1e6] W/(m K)`), cell-Peclet weight $w_\mathrm{res} = \mathrm{clamp}(Pe_\mathrm{cell}/2.0, 0, 1)$ from $Pe_\mathrm{cell} = |\mathbf{q}_D|\min(\Delta x, \Delta y)\rho_f c_{p,f}/k_\mathrm{cond}$ (`Pe_crit = 2.0`), and Picard memory `k_hydro_m` (`picard_damping = 0.5`, reset to $0$ whenever subfreezing, inside the core, or in sticky air).

**Where this is checked.** `test/test_hydrothermal_convection.jl` and [Hydrothermal Convection & Spherical Cell Flow](../validation/hydrothermal_flow.md).


---

## Saline-Brine Freezing-Point Depression and Alkaline Pore Fluids

### Sub-Zero Liquidus Depression and Alkaline pH Regime

Dissolved chloride and bicarbonate salts lower the freezing temperature of pore water below 273 K.
Sub-zero liquid brines allow silicate hydration and carbonate precipitation to continue in cold outer shells ([Marion, 2001](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); [Matsumoto et al., 2024](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); [Bhattacharjee et al., 2026](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
When `thermodynamics.brine_freezing_active = true` (default `false`), the 2-D solver follows a concave liquidus curve down to the sodium-bicarbonate-chloride-ice (`NaHCO3-NaCl-H2O`) eutectic floor at 251.55 K:

$$T_\mathrm{liq}(w_\mathrm{salt}) = T_\mathrm{pure} - \left(0.78\,u + 0.22\,u^2\right)\left(T_\mathrm{pure} - T_\mathrm{eut,brine}\right), \qquad u = \min\!\left(\frac{w_\mathrm{salt}/(1 - w_\mathrm{salt})}{w_\mathrm{eut}/(1 - w_\mathrm{eut})},\,1\right)$$

Here $T_\mathrm{liq}$ is the brine liquidus temperature in K, $w_\mathrm{salt} \in [0, 1]$ is the dissolved salt mass fraction in the aqueous fluid, $u \in [0, 1]$ is the salt-to-water mass ratio divided by its eutectic value (0 for pure water, 1 at the eutectic), $T_\mathrm{pure}$ is the pure-ice melting temperature (`tmfluidphase`), and $T_\mathrm{eut,brine} = 251.55\;\text{K}$ at $w_\mathrm{eut} = 0.2369$ ([Marion, 2001](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
At $w_\mathrm{salt} = 0.10$ and `tmfluidphase = 273.0 K`, the liquidus drops to $266.41\;\text{K}$ and forward hydration starts above $268.41\;\text{K}$.
Inside the 2-D solver, $T_\mathrm{liq}$ shifts pore-ice latent heat, liquid-water viscosity, Darcy dry-water resistance, and silicate hydration, while lowering the surface venting seal to $\min(T_\mathrm{freeze,vent}, T_\mathrm{liq})$.
It stays decoupled from the ammonia-water helper in [Outgassing, Cryogenic Venting & Escape](degassing_and_venting.md).

For post-processing outside the 2-D loop, `evaluate_ci_fluid_ph` interpolates a straight line between the mineral-buffered $W/R = 1$ values of [Zolotov (2012)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation) (10.5 at 298.15 K to 8.7 at 423.15 K), returning `NaN` once hydration exhausts free liquid at $W/R \le 0.13$.

!!! details "Configuration defaults, ammonia decoupling, and subgrid convection"
    Defaults in `[thermodynamics]` ([Configuration Schema](../reference/config_schema.md#thermodynamics)) are `brine_freezing_active = false`, `w_salt_brine = 0.0`, `T_eutectic_brine = 251.55`, and `w_eutectic_brine = 0.2369` (`0.127 mol/kg NaHCO3 + 5.13 mol/kg NaCl`).
    Enabling both `brine_freezing_active` and `volatile_mixture.active` (`X_ice_NH3 > 0`) warns that 2-D fusion uses $T_\mathrm{liq}$ while `compute_mixture_freezing_point` stays standalone (optional `T_eutectic_solute`).
    Grid-scale Darcy flow convects above $T_\mathrm{liq}$, whereas subgrid Nusselt enhancement uses `hydrothermal.T_surface_ref` (`273.15 K`).
    Helper `evaluate_ci_fluid_ph` throws `DomainError` outside `[298.15, 423.15] K` unless `allow_extrapolation = true` (`[240.0, 523.15] K`).

**Known limit.** Between 5 and 20 wt % salt, $T_\mathrm{liq}$ matches the measured binary `NaCl-H2O` liquidus ([Hall et al., 1988](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)) within `0.20` K.
Below $T_\mathrm{liq}$, the 2-D solver treats pores as frozen and places the 2 K pure-ice fusion ramp at $T_\mathrm{liq}$ with pure-water latent heat and transport properties rather than resolving coexisting ice and brine down to $T_\mathrm{eut,brine}$.

**Where this is checked.** `test/test_aqueous_isotope_library.jl`.

### Equilibrium Carbonate, Silicate, and Carbon-Species Isotope Fractionations

Secondary carbonates, magnetite, and serpentine record the oxygen, carbon, and magnesium isotope compositions of parent-body fluids ([Guo and Eiler, 2007](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); [Kita et al., 2024](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); [Yoshimura et al., 2024](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); [Bhattacharjee et al., 2026](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
Four quantities report these compositions in permil ($\text{‰}$):
- Heavy-to-light ratio $R$ defines $\alpha_{A\text{-}B} = R_A / R_B$, reported as $1000\ln\alpha_{A\text{-}B}$ (positive when phase $A$ prefers the heavy isotope).
- Delta notation measures enrichment against standard $R_\mathrm{std}$ via $\delta = (R_\mathrm{sample}/R_\mathrm{std} - 1)\times 1000$.
- Triple-oxygen exponent $\theta_{A\text{-}B} = \ln{}^{17}\alpha_{A\text{-}B}/\ln{}^{18}\alpha_{A\text{-}B}$ links $^{17}\mathrm{O}/^{16}\mathrm{O}$ and $^{18}\mathrm{O}/^{16}\mathrm{O}$ fractionation.
- Anomaly $\Delta^{17}\mathrm{O}$ uses linear $\delta^{17}\mathrm{O} - 0.52\,\delta^{18}\mathrm{O}$ ([Clayton et al., 1991](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)), logarithmic $1000[\ln(1 + \delta^{17}\mathrm{O}/1000) - \beta\ln(1 + \delta^{18}\mathrm{O}/1000)]$ ($\beta = 0.528$; [Young et al., 2016](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)), or power-law $[(1 + \delta^{17}\mathrm{O}/1000)/(1 + \delta^{18}\mathrm{O}/1000)^\lambda - 1]\times 1000$ ($\lambda = 0.5164$; [Santrock et al., 1985](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).

Low-order calibrations follow inverse-temperature curves:

$$1000\ln\alpha_{A\text{-}B}(T) = A\frac{10^6}{T^2} + B\frac{10^3}{T} + C$$

Here $T$ is temperature in K and $(A, B, C)$ are pair constants.
Other models evaluate $10^3/T$ or $10^6/T^2$ polynomials, linear Celsius fits for dissolved inorganic carbon (DIC: $\mathrm{CO_2(aq)}$, $\mathrm{HCO_3^-}$, $\mathrm{CO_3^{2-}}$), or $1/T^2$ interpolation on density-functional theory (DFT) tables with a 5 K step.
Routines enforce calibrated bounds by default (`allow_extrapolation = false`); `allow_extrapolation = true` extends $1/T^2$ laws to 240 K (`:horita2014` $^{13}\mathrm{C}$ to `[240, 623.15] K`, `:species_sum` DIC linearly over `[240, 350] K`), whereas `:chacko2008`, `:deines2004`, `:saccocia2009`, and `:seawater_fit` never extrapolate.

!!! details "Calibrated isotope systems, sign corrections, and non-extrapolable guards"
    - **Carbonate $^{18}\mathrm{O}/^{16}\mathrm{O}$ and $\theta$:** `carbonate_water_18O_fractionation` and `carbonate_mineral_18O_fractionation` provide `:zheng1999` (`39.10`, `31.79` permil dolomite-water at 273.15 K, 298.15 K; `:zheng1999_qtz` on `carbonate_mineral_18O_fractionation` gives `4.44` permil calcite-aragonite at 298.15 K; [Zheng, 1999](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)), `:horita2014` ([Horita, 2014](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)), `:bhattacharjee2025` with `carbonate_water_triple_O_theta` ([Bhattacharjee et al., 2025](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)), and `:chacko2008` (`[273.15, 403.15] K` vs water, `[273.15, 1273.15] K` inter-carbonate; [Chacko and Deines, 2008](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
    - **Serpentine and $\mathrm{CO_2(g)}$ $^{18}\mathrm{O}/^{16}\mathrm{O}$:** `serpentine_water_18O_fractionation` provides `:wenner1971` (`12.50`, `8.47` permil at 301.15 K, 344.15 K; [Wenner and Taylor, 1971](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)) and `:saccocia2009` (`[523.15, 723.15] K`; [Saccocia et al., 2009](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)), plus `co2_water_18O_fractionation` and `co2_water_triple_O_theta`.
    - **Carbon-13 and magnesium-26:** `carbonate_co2_13C_fractionation` fixes an inverted CaltechDATA column header for [Bhattacharjee et al. (2025)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation) (matching Fig. 5b); `carbonate_mineral_13C_fractionation` uses [Deines (2004)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation) and [Deines (2005)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation) (siderite $C_1 = -2.82764$); `dic_co2_13C_fractionation` at 296.35 K gives `7.82` (`:species_sum`) and `8.09` (`:seawater_fit`) permil for `output = :epsilon` (`7.79` permil default `:ln_alpha`; [Zhang et al., 1995](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)); `gas_carbon_13C_fractionation` pairs 253 K, 291 K anchors (`103.3`, `84.5`, `82.7`, `67.3` permil; [Bhattacharjee et al., 2026](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)) with [Richet et al. (1977)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); `carbonate_mg_26Mg_fractionation` adds `:yoshimura2024` dolomite ([Yoshimura et al., 2024](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).

**Known limit.** Model `:yoshimura2024` scales one 298.15 K anchor as $(298.15/T)^2$ (`[273.15, 423.15] K`), `:bhattacharjee2026` interpolates two anchors (`[253, 350] K`), and unscaled `:bhattacharjee2025` dolomite $^{18}\mathrm{O}$ lies 3.5 to 5.2 permil below `:horita2014`.

**Where this is checked.** `test/test_aqueous_isotope_library.jl`.

### Decoupled Aqueous Isotope Evolution and Water-Rock Flux Tracking

Forward geochemical post-processing maps marker temperature and fluid-flux histories onto synthetic carbonate $\delta^{13}\mathrm{C}$, $\delta^{18}\mathrm{O}$, $\Delta^{17}\mathrm{O}$, $\delta^{26}\mathrm{Mg}$, and cation-ratio trajectories.
These routines run decoupled from the 2-D hydromechanical solver.
Isotope tracking therefore leaves the thermal and mechanical evolution unchanged.
Enable `output.track_water_rock_ratio = true` (default `false`) to record cumulative fluid flow per marker during a 2-D run.

Before Runge-Kutta advection, each liquid porous rock marker integrates a grid-independent fluid-to-solid mass-flux length increment $\Delta L_{\mathrm{WR}}$ [m] into `WR_flux_m` [m]:

$$\Delta L_{\mathrm{WR}} = \frac{\rho_f \, |\mathbf{q}_D|}{(1 - \phi)\,\rho_s}\,\Delta t$$

Here $\rho_f$ [kg m$^{-3}$] is liquid pore-fluid density evaluated at marker temperature, and $|\mathbf{q}_D|$ [m s$^{-1}$] is cell-centered Darcy flux magnitude.
Porosity is $\phi$, solid rock reference density is $\rho_s$ (`materials.rhosolidm[tm]`, [kg m$^{-3}$]), and time step duration is $\Delta t$ [s].
Dividing `WR_flux_m` by a reaction-zone path length $L$ [m] gives the local cumulative mass water-to-rock ratio $W/R_{\mathrm{mass}}$.
Sticky-air markers, frozen rock markers at or below the effective melting temperature, and dry `porosity.model = :henke2012` runs accumulate zero flux length.

!!! details "Decoupled geochemical and isotope forward models"
    - **Closed-system carbon oxidation and cation paragenesis:** `closed_system_carbon_oxidation` models reversible equilibrium and Rayleigh oxidation of $\mathrm{CO}$ or $\mathrm{CH}_4$ to $\mathrm{CO}_2$ ([Bhattacharjee et al., 2026](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
      Coupled $\mathrm{Fe}^{3+}$ reduction consumes `2` mol $\mathrm{Fe}^{3+}$ per mol $\mathrm{CO}$ or `8` mol $\mathrm{Fe}^{3+}$ per mol $\mathrm{CH}_4$.
      `carbonate_cation_paragenesis` tracks aqueous $\mathrm{Mn}^{2+}/\mathrm{Fe}^{2+}$ and $\mathrm{Mg}^{2+}/\mathrm{Fe}^{2+}$ ratios across dolomite and breunnerite growth.
      `siderite_precipitation_kinetics` evaluates the 25 $^\circ$C solubility product $K_{\mathrm{sp}}$ (`log10_Ksp = -10.24`; [Fosbøl et al., 2010](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)) and saturation index $\mathrm{SI} = \log_{10}(\mathrm{IAP}/K_{\mathrm{sp}})$.
      It flags homogeneous nucleation above `SI = 2.6`, seeded growth rate, and low-temperature $\mathrm{Mg}$ exclusion below `328.15 K` ([Sengupta et al., 2020](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
    - **Methanogenesis Rayleigh carbon-13:** `methanogenesis_rayleigh_13C` models open-system $\mathrm{CH}_4$ loss from dissolved inorganic carbon via remaining fraction $F = \exp(-K p^2 / 2)$ ([Guo and Eiler, 2007](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
      Here $K$ (default `0.66`) is the dimensionless methanogenesis-hydration coupling constant and $p = n_{\mathrm{O,rock,reacted}}/n_{\mathrm{O,water,init}}$ is the reacted rock-to-water oxygen ratio.
      With default kinetic $\alpha = 0.910$, initial $\delta^{13}\mathrm{C}_{\mathrm{DIC},0} = 22.8$ permil, and $+0.9$ permil carbonate offset, Eq. 4 carbonate $\delta^{13}\mathrm{C}$ rises from `39.10` to `65.76` permil over $p = 0.72$ to $1.19$.
    - **Phyllosilicate magnesium drawdown:** `phyllosilicate_mg_drawdown` tracks Rayleigh $\mathrm{Mg}^{2+}$ uptake into phyllosilicates with default fractionation factor $\alpha_{25} = 1.00024$ ([Yoshimura et al., 2024](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
      At `80%` $\mathrm{Mg}$ removal, residual fluid $\delta^{25}\mathrm{Mg}$ shifts by `-0.386` permil while conserving bulk $\delta^{25}\mathrm{Mg}$ and $\delta^{26}\mathrm{Mg}$.
    - **Triple-oxygen water-rock exchange and trajectory driver:** `closed_box_water_rock_triple_O` uses exact `9/7` serpentine hydration stoichiometry over $0 \le p < 3.5$ ([Clayton and Mayeda, 1999](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); [Guo and Eiler, 2007](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); [Kita et al., 2024](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
      Equilibrium carbonate $(\delta^{18}\mathrm{O}, \delta^{17}\mathrm{O})$ maps in ratio space so $\Delta'^{17}\mathrm{O}_{\mathrm{carb}} - \Delta'^{17}\mathrm{O}_w = (\theta - 0.528)\,1000\ln{}^{18}\alpha$.
      `water_rock_mass_to_oxygen_ratio` converts $W/R_{\mathrm{mass}}$ to oxygen-atom ratio $R_O$.
      `step_advective_water_rock_triple_O` integrates the advective-exchange balance of [Young (2001)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) and [Palguta et al. (2010)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation) in logarithmic $\delta'$-space using an exact $2\times 2$ matrix exponential.
      `run_aqueous_isotope_trajectory` combines these components along a marker trajectory for CI (Ivuna-type) carbon oxidation, CM (Mighei-type) methanogenesis, and closed-box or advective oxygen exchange.

**Known limit.** Decoupled trajectories do not feed carbonate mass or latent heat back into the 2-D porosity, density, or energy equations.
`WR_flux_m` uses reference solid rock density `materials.rhosolidm[tm]` rather than hydrated serpentine density.
Closed-box hydration requires free liquid water ($p < 3.5$), and reversible carbon oxidation, Mg drawdown, and closed-box water oxygen balance use linear $\delta$-space mass-balance equations.

**Where this is checked.** `test/test_aqueous_isotope_evolution.jl`, `test/test_validation_aqueous_isotopes.jl`, and [Aqueous Geochemistry and Stable Isotopes](../validation/aqueous_isotopes.md).
