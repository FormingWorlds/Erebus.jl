# Tutorial: 2D Hydrothermal Circulation

This tutorial walks through setting up and running a two-dimensional hydrothermal circulation simulation in `Erebus.jl` at $32 \times 32$ cell resolution ($Nx = 33, Ny = 33$).

The simulation couples:
1. Radiogenic decay heating of $^{26}\text{Al}$ in a porous planetesimal.
2. Phase change from frozen pore ice to liquid water at $T_m = 273.0\text{ K}$.
3. Darcy thermal buoyancy driven by temperature-dependent fluid density.
4. Arrhenius fluid viscosity that enhances Darcy percolation in warm interior rock.
5. Dynamic hydrofracture permeability enhancement driven by fluid overpressure.

---

## Physical Setup

We model a porous planetesimal with radius $R_{\text{planet}} = 50\,000\text{ m}$ ($100\text{ km}$ diameter) in a $140\,000\text{ m} \times 140\,000\text{ m}$ computational domain. The planetesimal center is located at $(x_c, y_c) = (70\,000\text{ m}, 70\,000\text{ m})$.

The planetesimal starts at an ambient temperature of $T_0 = 170\text{ K}$. Short-lived $^{26}\text{Al}$ ($t_{1/2} \approx 0.717\text{ Ma}$) heats the rocky interior:

$$Q_{\text{rad}}(t) = Q_0 \exp\left(-\frac{t \ln 2}{\tau_{1/2}}\right)$$

### Key Coupled Mechanisms

1. **Water Melting and Viscosity Drop**:
   Below $273.0\text{ K}$, pore water is immobile ice ($\eta_{\text{ice}} = 10^{12}\text{ Pa}\cdot\text{s}$). Above $273.0\text{ K}$, ice melts to liquid water whose viscosity follows the Arrhenius relation:
   $$\eta_f(T) = \eta_{f0} \exp\left[\frac{E_a}{R} \left(\frac{1}{T} - \frac{1}{T_{\text{ref}}}\right)\right]$$
   where $\eta_{f0} = 1.0 \times 10^{-3}\text{ Pa}\cdot\text{s}$, reference temperature $T_{\text{ref}} = 293.15\text{ K}$, and activation energy $E_a = 15.0\text{ kJ/mol}$. Melting lowers viscosity by 15 orders of magnitude, unlocking Darcy flow.

2. **Thermal Buoyancy**:
   Liquid water expands with temperature above the melting point $T_{\text{melt}} = 273.0\text{ K}$:
   $$\rho_f(T) = \rho_{f0} \max\left(0.1, 1 - \alpha_f (T - T_{\text{melt}})\right)$$
   This variation drives Darcy flux $\mathbf{q}^D$ under gravity:
   $$\mathbf{q}^D = -\frac{k_\phi}{\eta_f(T)} \left(\nabla P_f - \rho_f(T) \mathbf{g}\right)$$

3. **Dynamic Hydrofracturing**:
   When pore fluid pressure $P_f$ exceeds confining pressure $P_t$ plus tensile strength $\sigma_t$, effective stress becomes tensile ($P_{\text{eff}} = P_t - P_f \le -\sigma_t$), opening hydraulic fractures that increase permeability.

For detailed governing equations, see [Governing Equations](../explanations/governing_equations.md).

---

## Simulation Configuration

The configuration is defined in `configs/hydrothermal_benchmark.toml`:

```toml
[grid]
xsize = 140000.0  # Domain width [m]
ysize = 140000.0  # Domain height [m]
Nx    = 33        # Grid points in x
Ny    = 33        # Grid points in y

[geometry]
spherical_metric = false  # This benchmark uses a 2-D disk
gravity_mode = "poisson2d"
rplanet  = 50000.0  # Radius [m]
rcrust   = 50000.0  # Crust radius [m]
xcenter  = 70000.0  # Center x [m]
ycenter  = 70000.0  # Center y [m]
psurface = 1000.0   # Surface pressure [Pa]

[time]
dt_initial = 3168.80878  # Timestep in Julian years (1e11 s)
dt_longest = 3168.80878  # Maximum timestep [yr]
start_time = 0.0          # Initial time [yr]
n_steps    = 15           # Total steps to compute

[thermodynamics]
surface_temperature = "insulated"  # Closed box: no heat loss
thermal_buoyancy     = true
fluid_viscosity_mode = "arrhenius"
fluid_viscosity_Ea   = 15000.0
fluid_viscosity_T0   = 293.15
fluid_viscosity_eta0 = 1.0e-3
tmfluidphase         = 273.0

[poroelasticity]
hydrofracture = true
kappa_frac    = 1000.0
gamma_frac    = 1.0
k_frac_max    = 1.0e-9

[materials]
tenssolidm = [5.0e4, 5.0e4, 1.0e8]
kphim0     = [1.0e-12, 1.0e-12, 1.0e-17]

[output]
output_dir  = "output_hydrothermal"
savematstep = 1
```

---

## Running the Simulation

Execute the benchmark using Julia:

```julia
using Erebus

cfg = load_config("configs/hydrothermal_benchmark.toml")
run_simulation(cfg)
```

During execution, `Erebus.jl` logs simulation progress at each timestep, reporting elapsed time, maximum interior temperature, and solver status.

To save and resume runs from intermediate checkpoints, see the [Outputs and Checkpoints Guide](../howto/outputs.md).

---

## Simulation Results and Analysis

After 15 timesteps ($t \approx 0.048\text{ Ma}$ after CAI formation), the temperature and pressure fields develop as shown:

![Hydrothermal Circulation Benchmark](../assets/hydrothermal_circulation_benchmark.png)

*Figure 1: Two-dimensional hydrothermal thermal and pressure fields in a 100 km diameter planetesimal on a $32 \times 32$ cell grid ($N_x = 33, N_y = 33$) run with `configs/hydrothermal_benchmark.toml` (`scripts/export_hydrothermal_data.jl` and `scripts/generate_hydrothermal_benchmark.py`; [Hubmann, 2022](../reference/bibliography.md#Primary-References); [Gerya, 2019](../reference/bibliography.md#Primary-References)). (a) Temperature field $T(x, y)$ showing central radiogenic heating from fresh $^{26}\text{Al}$ decay reaching $T_{\text{max}} = 371.8\text{ K}$ with conductive cooling toward the surface. (b) Darcy flux magnitude $\|\mathbf{q}^D\|$ in the melted core ($T > 273\text{ K}$). (c) Pore fluid pressure field $P_f$, decreasing from $2.19\text{ MPa}$ at the center to $0\text{ MPa}$ at the outer boundary. (d) Radial profiles from center to surface, showing central lithostatic and pore fluid pressures reaching $P_t \approx P_f \approx 2.19\text{ MPa}$.*

---

### Physical Observations

1. **Pore Ice Melting**: In steps 1 through 7 ($T < 273\text{ K}$), pore water remains frozen solid ice with negligible Darcy velocity. At step 8 ($t \approx 0.025\text{ Ma}$), the warm interior crosses $273\text{ K}$, melting pore ice into liquid water.
2. **Darcy Mobility**: Liquid water viscosity drops from $10^{12}\text{ Pa}\cdot\text{s}$ to $1.2 \times 10^{-3}\text{ Pa}\cdot\text{s}$. In radially symmetric heating, fluid remains in hydrostatic equilibrium. Non-radial perturbations or heterogeneities are required to break symmetry and initiate macroscopic convective cells.
3. **Pore Pressure Equilibrium**: Lithostatic confining pressure reaches $2.19\text{ MPa}$ at the center. Pore fluid pressure equilibrates with the solid matrix ($P_f \approx P_t$), maintaining non-negative effective stress ($P_{\text{eff}} \ge 0$).

### Boiling Temperature of the Pore Water

The run keeps melted pore water liquid at every temperature.
To see where real water would boil, compare the temperatures of Figure 1 with the boiling temperatures at 2 pressures:

```julia
T_centre = Erebus.boiling_temperature(2.19e6)  # 490 K at 2.19 MPa
T_open = Erebus.boiling_temperature(1.0e3)     # 280 K at 1 kPa
L_open = Erebus.heat_of_boiling(T_open)        # 2.48e6 J/kg
```

The 371.8 K in Figure 1 are below the boiling temperature at the central pressure of 2.19 MPa.
In pores that are open to the surface (1 kPa), the same water would boil from 280 K on.
[Boiling of Pore Water](../explanations/pore_water_boiling.md) explains why the pressure matters.

### Water bound in serpentine

At the same temperature, rock can lose water near the surface and retain it at depth.
To test how pressure changes the result, use the mineral data for lizardite, a form of serpentine.
Run the example from the repository root with `julia --project=.`.
It evaluates the equilibrium at two pressures without a flow calculation.

```julia
using Erebus

cfg = Erebus.load_config("""
[reaction]
active = true
equilibrium_mode = "mineral_data"
delta_H = 75000.0
delta_H_liquid = 40000.0

[thermodynamics]
surface_temperature = "insulated"
""")

for pressure in (1e6, 2.8e6)
    transition = Erebus.serpentine_temperature(pressure)
    ratio = Erebus.compute_reaction_constant(590.0, pressure, 0.0; cfg=cfg.reaction)
    wet = 1 / (1 + ratio)
    println((pressure / 1e6, round(transition; digits=1), round(wet; digits=3)))
end
```

The first number is the pressure of the overlying rock plus the surface pressure, in megapascals (MPa).
The second gives the equilibrium breakdown temperature in kelvin (K).
The last gives the fraction of wet silicate at 590 K if the pores supply enough water.
The ratio of dry to wet silicate uses zero excess Gibbs energy (J/mol) at equilibrium.

At 1 MPa, the breakdown temperature is 570.6 K.
At 2.8 MPa, it rises to 606.6 K.
The sample at 590 K therefore changes from almost dry to almost fully hydrated as pressure increases.
Try 600 K in place of 590 K and compare the wet fractions.

The reaction takes 40000 J/mol for release into liquid water.
The steam setting is 75000 J/mol.
This example leaves boiling off, so the reaction uses the liquid value.
See [how the mineral data set the breakdown temperature](../explanations/hydration_and_hydrothermal.md#Breakdown-of-lizardite-at-rock-pressure) and [the pressure check](../validation/serpentine.md#Pressure-at-the-centre-and-half-radius).

---

**Where this is checked.** `test/test_integration.jl` runs 2 steps of `configs/hydrothermal_benchmark.toml` and verifies that temperature stays finite and positive and that Darcy flux stays finite.

## Next Steps

- [How to Configure Simulations](../howto/configuration.md): Set boundary conditions, material properties, and physical switches.
- [Parameter Exploration](../howto/parameter_exploration.md): Script parameter sweeps across planetesimal properties.
- [Outputs and Checkpoints](../howto/outputs.md): Inspect field data in JLD2 files and resume simulations.
- [Ice, Hydration & Hydrothermal Flow](../explanations/hydration_and_hydrothermal.md): Review Arrhenius water viscosity, serpentine hydration, and subgrid convection formulations.
- [Hydrothermal Convection & Spherical Cell Flow](../validation/hydrothermal_flow.md): Review full-loop Rayleigh-Darcy convection validation.
