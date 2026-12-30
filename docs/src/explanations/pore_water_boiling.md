# Boiling of Pore Water

At which temperature does pore water boil, and how much heat does this take?
`Erebus.jl` has functions for both values, but no run boils water: above its melting point, pore water stays liquid at every temperature.

Both values depend on the pressure $p$ of the steam.
In open pores, at the default surface pressure of 1 kPa, water boils at 280 K and takes 2.48 MJ/kg.
In a body with a radius of 50 km and a density of 2200 kg/m$^3$ everywhere, the pressure in the centre is 1.7 MPa.
Steam at this pressure forms at 477 K and takes 1.92 MJ/kg.
The tutorial [2D Hydrothermal Circulation](../tutorials/hydrothermal_circulation.md#Boiling-Temperature-of-the-Pore-Water) compares the temperatures of a run with boiling temperatures.

---

## Boiling Temperature

The vapour pressure $p_s(T)$ is the pressure of steam in balance with liquid water at the temperature $T$ in K.
Water boils when its vapour pressure reaches the pressure on the steam.
`Erebus.boiling_temperature(p)` therefore returns the temperature $T_b$ at which $p_s(T_b) = p$, for $p$ in Pa.

The curve $p_s(T)$ is the equation of [Wagner and Pruss (1993)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) for pure water.
Salt raises the boiling temperature; the functions take no salt content.

**Where this is checked.** `test/test_boiling.jl` and [Boiling point and heat of boiling of water](../validation/hydrothermal_flow.md#Boiling-point-and-heat-of-boiling-of-water).

---

## Heat of Boiling

The heat of boiling $L$ in J/kg turns 1 kg of liquid water into steam.
The law of Clausius and Clapeyron gives it as the temperature times the slope of the vapour pressure curve times the volume that 1 kg gains:

$$L(T) = T \frac{\mathrm{d}p_s}{\mathrm{d}T} \left(\frac{1}{\rho_\mathrm{steam}} - \frac{1}{\rho_\mathrm{liquid}}\right)$$

Here $\rho_\mathrm{steam}$ and $\rho_\mathrm{liquid}$ are the densities of steam and liquid water at the boiling temperature in kg/m$^3$, from the same paper.
`Erebus.heat_of_boiling(T)` returns $L$ for the boiling temperature $T$ in K.
The heat falls with temperature and reaches 0 at the critical point (647.096 K), where the 2 densities are equal.

**Where this is checked.** `test/test_boiling.jl` and [Boiling point and heat of boiling of water](../validation/hydrothermal_flow.md#Boiling-point-and-heat-of-boiling-of-water).

---

## Limits

Liquid water and steam exist side by side only between 2 points.
At the triple point (273.16 K, 611.657 Pa) ice, liquid and steam meet.
At the critical point (647.096 K, 22.064 MPa) liquid and steam become the same fluid.
The functions treat other input as follows:

- a pressure below 611.657 Pa, or one that is not finite, gives a `DomainError`;
- a temperature outside 273.16 to 647.096 K gives a `DomainError`;
- a finite pressure of 22.064 MPa or more gives $T_b = \infty$: nothing boils.

The section [`[boiling]`](../reference/config_schema.md#%5Bboiling%5D) of a configuration file names the boiling pressure of a body.
`load_config` checks the pressure settings.
The heat and flow solver requires `boiling.mode = "off"`.
With [the mineral law](hydration_and_hydrothermal.md#Breakdown-of-lizardite-at-rock-pressure), the boiling diagnostic uses the same rock pressure as the reaction.
The other laws use the pore pressure for this diagnostic.
Only the mineral law accepts `reaction.delta_H_liquid` at the start of a run.

**Where this is checked.** `test/test_boiling.jl`.
